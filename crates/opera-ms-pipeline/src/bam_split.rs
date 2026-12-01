//! Splitting a coordinate-sorted BAM file by groups of its reference
//! sequences, in one pass: one BAM per group, whose header lists only the
//! group's sequences. A tool run on one group (freebayes in the polishing)
//! then loads the header and index of its group only, not those of the
//! whole assembly (13.7 GB per freebayes on a 10M-contig assembly).
//!
//! The records are copied as they are, except their reference numbers
//! (renumbered in the group, in the original order, so a group's BAM stays
//! sorted) and, for a mate on a sequence of another group, the mate's
//! reference and position (set to none: `*` and 0 in SAM). Records with
//! no reference (unmapped, at the end) are dropped. The header keeps the
//! original lines except `@SQ`, written for the group's sequences.
//!
//! BGZF (the BAM compression) is read and written here: blocks are
//! decompressed in parallel, and each group's blocks compressed in
//! parallel (level 1: the files are temporary).

use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::thread;

use anyhow::{Context, Result, bail, ensure};
use flate2::{Compress, Compression, Crc, Decompress, FlushCompress, FlushDecompress, Status};

/// Uncompressed bytes per BGZF block, as htslib writes them.
const BLOCK_DATA: usize = 0xff00;

/// Compressed blocks decompressed at once (about 260 MB of BAM data).
const BATCH_BLOCKS: usize = 4096;

/// The empty block that ends a BGZF file.
const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// What a split did.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct SplitStats {
    /// Records written (all groups).
    pub records: u64,
    /// Records without a reference, dropped.
    pub unplaced: u64,
    /// Records whose mate is on another group's sequence.
    pub mates_elsewhere: u64,
}

/// One compressed BGZF block, read whole; `None` at the end of the file.
fn read_block(r: &mut impl Read) -> Result<Option<Vec<u8>>> {
    let mut head = [0u8; 12];
    let mut got = 0;
    while got < head.len() {
        let n = r.read(&mut head[got..])?;
        if n == 0 {
            ensure!(got == 0, "truncated BGZF block");
            return Ok(None);
        }
        got += n;
    }
    ensure!(
        head[0] == 0x1f && head[1] == 0x8b && head[2] == 8 && head[3] & 4 != 0,
        "not a BGZF block"
    );
    let xlen = usize::from(u16::from_le_bytes([head[10], head[11]]));
    let mut extra = vec![0u8; xlen];
    r.read_exact(&mut extra).context("truncated BGZF block")?;
    // the BC subfield gives the block size
    let mut bsize = None;
    let mut i = 0;
    while i + 4 <= extra.len() {
        let len = usize::from(u16::from_le_bytes([extra[i + 2], extra[i + 3]]));
        if extra[i] == b'B' && extra[i + 1] == b'C' && len == 2 && i + 6 <= extra.len() {
            bsize = Some(usize::from(u16::from_le_bytes([extra[i + 4], extra[i + 5]])) + 1);
        }
        i += 4 + len;
    }
    let bsize = bsize.context("BGZF block without its size")?;
    ensure!(bsize >= 12 + xlen + 8, "invalid BGZF block size");
    let mut block = Vec::with_capacity(bsize);
    block.extend_from_slice(&head);
    block.extend_from_slice(&extra);
    block.resize(bsize, 0);
    r.read_exact(&mut block[12 + xlen..])
        .context("truncated BGZF block")?;
    Ok(Some(block))
}

/// The data of a compressed block (CRC checked).
fn inflate(block: &[u8]) -> Result<Vec<u8>> {
    let xlen = usize::from(u16::from_le_bytes([block[10], block[11]]));
    let n = block.len();
    let crc = u32::from_le_bytes(block[n - 8..n - 4].try_into()?);
    let size = u32::from_le_bytes(block[n - 4..].try_into()?) as usize;
    let mut out = Vec::with_capacity(size);
    let status = Decompress::new(false)
        .decompress_vec(&block[12 + xlen..n - 8], &mut out, FlushDecompress::Finish)
        .context("corrupt BGZF block")?;
    ensure!(
        status == Status::StreamEnd && out.len() == size,
        "corrupt BGZF block"
    );
    let mut check = Crc::new();
    check.update(&out);
    ensure!(check.sum() == crc, "BGZF block: CRC mismatch");
    Ok(out)
}

/// `data` (at most `BLOCK_DATA` bytes) as one BGZF block.
fn deflate(data: &[u8], level: Compression) -> Result<Vec<u8>> {
    let mut cdata = Vec::with_capacity(data.len() + 1024);
    let status = Compress::new(level, false)
        .compress_vec(data, &mut cdata, FlushCompress::Finish)
        .context("cannot compress a BGZF block")?;
    ensure!(status == Status::StreamEnd, "cannot compress a BGZF block");
    let total = 18 + cdata.len() + 8;
    let bsize = u16::try_from(total - 1).context("BGZF block too large")?;
    let mut block = Vec::with_capacity(total);
    block.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0,
    ]);
    block.extend_from_slice(&bsize.to_le_bytes());
    block.extend_from_slice(&cdata);
    let mut crc = Crc::new();
    crc.update(data);
    block.extend_from_slice(&crc.sum().to_le_bytes());
    block.extend_from_slice(&u32::try_from(data.len())?.to_le_bytes());
    Ok(block)
}

/// The decompressed BAM stream, read a batch of blocks at a time.
struct Stream {
    reader: BufReader<File>,
    buf: Vec<u8>,
    pos: usize,
    threads: usize,
    done: bool,
}

impl Stream {
    fn available(&self) -> usize {
        self.buf.len() - self.pos
    }

    /// Decompresses the next batch of blocks (in parallel); false at the
    /// end of the file.
    fn fill(&mut self) -> Result<bool> {
        if self.done {
            return Ok(false);
        }
        let mut blocks = Vec::with_capacity(BATCH_BLOCKS);
        while blocks.len() < BATCH_BLOCKS {
            match read_block(&mut self.reader)? {
                Some(block) => blocks.push(block),
                None => {
                    self.done = true;
                    break;
                }
            }
        }
        if blocks.is_empty() {
            return Ok(false);
        }
        let per = blocks.len().div_ceil(self.threads.max(1));
        let parts: Vec<Result<Vec<Vec<u8>>>> = thread::scope(|s| {
            let handles: Vec<_> = blocks
                .chunks(per)
                .map(|chunk| s.spawn(move || chunk.iter().map(|b| inflate(b)).collect()))
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().unwrap_or_else(|_| bail!("a BGZF thread panicked")))
                .collect()
        });
        self.buf.drain(..self.pos);
        self.pos = 0;
        for part in parts {
            for data in part? {
                self.buf.extend_from_slice(&data);
            }
        }
        Ok(true)
    }

    /// Makes `n` bytes available; false if the file ends before.
    fn need(&mut self, n: usize) -> Result<bool> {
        while self.available() < n {
            if !self.fill()? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn take(&mut self, n: usize) -> Result<&[u8]> {
        ensure!(self.need(n)?, "truncated BAM file");
        let start = self.pos;
        self.pos += n;
        Ok(&self.buf[start..start + n])
    }

    fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into()?))
    }
}

/// One group's output BAM.
struct GroupOut {
    path: String,
    out: BufWriter<File>,
    /// Uncompressed data not yet written.
    pending: Vec<u8>,
}

impl GroupOut {
    /// Compresses and writes the full blocks of `pending` (all of it if
    /// `last`, then the end-of-file block).
    fn write_blocks(&mut self, last: bool) -> Result<()> {
        let full = if last {
            self.pending.len()
        } else {
            self.pending.len() / BLOCK_DATA * BLOCK_DATA
        };
        for chunk in self.pending[..full].chunks(BLOCK_DATA) {
            let block = deflate(chunk, Compression::fast())?;
            self.out
                .write_all(&block)
                .with_context(|| format!("cannot write {}", self.path))?;
        }
        self.pending.drain(..full);
        if last {
            self.out
                .write_all(&EOF_BLOCK)
                .and_then(|()| self.out.flush())
                .with_context(|| format!("cannot write {}", self.path))?;
        }
        Ok(())
    }
}

/// Writes the pending blocks of every group, groups in parallel.
fn write_groups(groups: &mut [GroupOut], threads: usize, last: bool) -> Result<()> {
    let per = groups.len().div_ceil(threads.max(1)).max(1);
    thread::scope(|s| {
        let handles: Vec<_> = groups
            .chunks_mut(per)
            .map(|chunk| {
                s.spawn(move || -> Result<()> {
                    for g in chunk {
                        if last || g.pending.len() >= BLOCK_DATA {
                            g.write_blocks(last)?;
                        }
                    }
                    Ok(())
                })
            })
            .collect();
        for h in handles {
            h.join()
                .unwrap_or_else(|_| bail!("a BGZF thread panicked"))?;
        }
        Ok(())
    })
}

fn push_i32(v: &mut Vec<u8>, x: i32) {
    v.extend_from_slice(&x.to_le_bytes());
}

/// Splits `input` into one BAM per group: `group_of` gives the group of
/// each reference sequence, by name (`None`: in no group, an error if a
/// record is on it); `outputs` the path of each group's BAM.
pub fn split_bam(
    input: &str,
    mut group_of: impl FnMut(&str) -> Option<usize>,
    outputs: &[String],
    threads: usize,
) -> Result<SplitStats> {
    let file = File::open(input).with_context(|| format!("cannot read {input}"))?;
    let mut s = Stream {
        reader: BufReader::with_capacity(8 << 20, file),
        buf: Vec::new(),
        pos: 0,
        threads,
        done: false,
    };
    let ctx = || format!("{input}: invalid BAM file");
    ensure!(s.take(4).with_context(ctx)? == b"BAM\x01", "{}", ctx());
    let l_text = usize::try_from(s.i32().with_context(ctx)?).with_context(ctx)?;
    let text = String::from_utf8_lossy(s.take(l_text).with_context(ctx)?)
        .trim_end_matches('\0')
        .to_string();
    let n_ref = usize::try_from(s.i32().with_context(ctx)?).with_context(ctx)?;

    // route[tid]: (group, tid in the group); the group's sequences
    let mut route: Vec<(usize, i32)> = Vec::with_capacity(n_ref);
    let mut refs: Vec<Vec<u8>> = vec![Vec::new(); outputs.len()];
    let mut counts = vec![0i32; outputs.len()];
    let mut sq_text: Vec<String> = vec![String::new(); outputs.len()];
    for _ in 0..n_ref {
        let l_name = usize::try_from(s.i32().with_context(ctx)?).with_context(ctx)?;
        let name_nul = s.take(l_name).with_context(ctx)?.to_vec();
        let l_ref = s.i32().with_context(ctx)?;
        let name =
            String::from_utf8_lossy(name_nul.strip_suffix(b"\0").unwrap_or(&name_nul)).into_owned();
        match group_of(&name) {
            Some(g) => {
                ensure!(g < outputs.len(), "{name}: no group {g}");
                route.push((g, counts[g]));
                counts[g] += 1;
                push_i32(&mut refs[g], i32::try_from(l_name)?);
                refs[g].extend_from_slice(&name_nul);
                push_i32(&mut refs[g], l_ref);
                let _ = std::fmt::Write::write_fmt(
                    &mut sq_text[g],
                    format_args!("@SQ\tSN:{name}\tLN:{l_ref}\n"),
                );
            }
            None => route.push((usize::MAX, -1)),
        }
    }
    // the header of each group: @HD first, the group's @SQ, the other lines
    let (hd, others): (Vec<&str>, Vec<&str>) = text
        .lines()
        .filter(|l| !l.starts_with("@SQ\t") && !l.is_empty())
        .partition(|l| l.starts_with("@HD\t"));
    let mut groups = Vec::with_capacity(outputs.len());
    for (g, path) in outputs.iter().enumerate() {
        let mut header = String::new();
        for line in &hd {
            header.push_str(line);
            header.push('\n');
        }
        header.push_str(&sq_text[g]);
        for line in &others {
            header.push_str(line);
            header.push('\n');
        }
        let mut pending = Vec::with_capacity(header.len() + refs[g].len() + 16);
        pending.extend_from_slice(b"BAM\x01");
        push_i32(&mut pending, i32::try_from(header.len())?);
        pending.extend_from_slice(header.as_bytes());
        push_i32(&mut pending, counts[g]);
        pending.extend_from_slice(&refs[g]);
        let file = File::create(path).with_context(|| format!("cannot write {path}"))?;
        groups.push(GroupOut {
            path: path.clone(),
            out: BufWriter::with_capacity(1 << 20, file),
            pending,
        });
    }
    drop((refs, sq_text));

    let mut stats = SplitStats::default();
    loop {
        // the complete records available
        while s.available() >= 4 {
            let p = s.pos;
            let size = i32::from_le_bytes(s.buf[p..p + 4].try_into()?);
            let size = usize::try_from(size).with_context(ctx)?;
            ensure!(size >= 32, "{}", ctx());
            if s.available() < 4 + size {
                break;
            }
            let record = &s.buf[p..p + 4 + size];
            let tid = i32::from_le_bytes(record[4..8].try_into()?);
            let mate = i32::from_le_bytes(record[24..28].try_into()?);
            s.pos += 4 + size;
            if tid < 0 {
                stats.unplaced += 1;
                continue;
            }
            let &(g, new_tid) = route.get(tid as usize).with_context(ctx)?;
            ensure!(
                g != usize::MAX,
                "{input}: a record is on a sequence in no group"
            );
            let out = &mut groups[g].pending;
            let at = out.len();
            out.extend_from_slice(record);
            out[at + 4..at + 8].copy_from_slice(&new_tid.to_le_bytes());
            if mate >= 0 {
                match route.get(mate as usize) {
                    Some(&(mg, mate_tid)) if mg == g => {
                        out[at + 24..at + 28].copy_from_slice(&mate_tid.to_le_bytes());
                    }
                    _ => {
                        out[at + 24..at + 28].copy_from_slice(&(-1i32).to_le_bytes());
                        out[at + 28..at + 32].copy_from_slice(&(-1i32).to_le_bytes());
                        stats.mates_elsewhere += 1;
                    }
                }
            }
            stats.records += 1;
        }
        write_groups(&mut groups, threads, false)?;
        if !s.fill()? {
            break;
        }
    }
    ensure!(s.available() == 0, "{input}: truncated BAM file");
    write_groups(&mut groups, threads, true)?;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A BAM record: (tid, pos, mate tid, name).
    fn record(tid: i32, pos: i32, mate: i32, name: &str) -> Vec<u8> {
        let mut r = Vec::new();
        push_i32(&mut r, tid);
        push_i32(&mut r, pos);
        r.push(u8::try_from(name.len() + 1).unwrap());
        r.push(60); // mapq
        r.extend_from_slice(&0u16.to_le_bytes()); // bin
        r.extend_from_slice(&0u16.to_le_bytes()); // n_cigar_op
        r.extend_from_slice(&1u16.to_le_bytes()); // flag
        push_i32(&mut r, 0); // l_seq
        push_i32(&mut r, mate);
        push_i32(&mut r, if mate >= 0 { 7 } else { -1 });
        push_i32(&mut r, 0); // tlen
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        let mut out = Vec::new();
        push_i32(&mut out, i32::try_from(r.len()).unwrap());
        out.extend_from_slice(&r);
        out
    }

    fn bam_data(refs: &[(&str, i32)], records: &[Vec<u8>]) -> Vec<u8> {
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for (name, len) in refs {
            text.push_str(&format!("@SQ\tSN:{name}\tLN:{len}\n"));
        }
        text.push_str("@PG\tID:minibwa\n");
        let mut d = b"BAM\x01".to_vec();
        push_i32(&mut d, i32::try_from(text.len()).unwrap());
        d.extend_from_slice(text.as_bytes());
        push_i32(&mut d, i32::try_from(refs.len()).unwrap());
        for (name, len) in refs {
            push_i32(&mut d, i32::try_from(name.len() + 1).unwrap());
            d.extend_from_slice(name.as_bytes());
            d.push(0);
            push_i32(&mut d, *len);
        }
        for r in records {
            d.extend_from_slice(r);
        }
        d
    }

    /// `data` as a BGZF file of small blocks (records across blocks).
    fn write_bgzf(path: &std::path::Path, data: &[u8], block: usize) {
        let mut f = File::create(path).unwrap();
        for chunk in data.chunks(block) {
            f.write_all(&deflate(chunk, Compression::default()).unwrap())
                .unwrap();
        }
        f.write_all(&EOF_BLOCK).unwrap();
    }

    fn read_bgzf(path: &str) -> Vec<u8> {
        let mut r = BufReader::new(File::open(path).unwrap());
        let mut out = Vec::new();
        while let Some(b) = read_block(&mut r).unwrap() {
            out.extend(inflate(&b).unwrap());
        }
        out
    }

    #[test]
    fn records_go_to_their_group_renumbered() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let refs = [("c0", 100), ("c1", 200), ("c2", 300)];
        // c0 and c2 in group 0, c1 in group 1
        let records = vec![
            record(0, 5, 2, "r1"),  // mate on c2: same group
            record(1, 6, 0, "r2"),  // mate on c0: other group
            record(2, 7, -1, "r3"), // no mate
            record(-1, -1, -1, "u"),
        ];
        write_bgzf(&input, &bam_data(&refs, &records), 37);
        let outputs: Vec<String> = (0..2)
            .map(|g| dir.path().join(format!("g{g}.bam")).display().to_string())
            .collect();
        let group = |name: &str| match name {
            "c0" | "c2" => Some(0),
            "c1" => Some(1),
            _ => None,
        };
        let stats = split_bam(input.to_str().unwrap(), group, &outputs, 3).unwrap();
        assert_eq!(
            stats,
            SplitStats {
                records: 3,
                unplaced: 1,
                mates_elsewhere: 1
            }
        );
        let mut r2 = record(0, 6, -1, "r2");
        r2[28..32].copy_from_slice(&(-1i32).to_le_bytes());
        let mut expected0 = bam_data(
            &[("c0", 100), ("c2", 300)],
            &[record(0, 5, 1, "r1"), record(1, 7, -1, "r3")],
        );
        // the original order: @HD, @SQ, @PG
        assert_eq!(read_bgzf(&outputs[0]), std::mem::take(&mut expected0));
        assert_eq!(read_bgzf(&outputs[1]), bam_data(&[("c1", 200)], &[r2]));
        // ends with the EOF block
        let bytes = std::fs::read(&outputs[1]).unwrap();
        assert!(bytes.ends_with(&EOF_BLOCK));
    }

    #[test]
    fn large_groups_span_several_blocks() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let name = "x".repeat(200);
        let records: Vec<Vec<u8>> = (0..2000).map(|i| record(0, i, 0, &name)).collect();
        let data = bam_data(&[("c0", 100_000)], &records);
        write_bgzf(&input, &data, BLOCK_DATA);
        let out = vec![dir.path().join("g.bam").display().to_string()];
        let stats = split_bam(input.to_str().unwrap(), |_| Some(0), &out, 2).unwrap();
        assert_eq!(stats.records, 2000);
        assert_eq!(read_bgzf(&out[0]), data);
    }
}
