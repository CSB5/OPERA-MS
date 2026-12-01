//! Short-read polishing: POLCA's method as pypolca runs it,
//! with the variant calling made parallel, optionally after Polypolish.
//!
//! pypolca maps the short reads (`bwa mem`, `samtools sort`; here minibwa,
//! whose index is multithreaded), calls
//! variants with one `freebayes -m 0 --min-coverage 3 -R 0 -p 1 -F 0.2 -E 0`
//! over the whole assembly (single-threaded: most of its time), and applies
//! the well-supported ones (`fix_consensus_from_vcf`). Here the contigs are
//! split into groups of similar total length and one freebayes runs per
//! group (`--targets`), in parallel, each on the group's own contigs and
//! alignments (`group_<g>.fa`, `group_<g>.bam` cut from the whole BAM by
//! `bam_split`: freebayes loads the header and indexes of its inputs, 13.7
//! GB on a 10M-contig assembly); the corrections are applied in Rust
//! with pypolca's rules in `--careful` mode (alt count >= 4 and >= 3 x the
//! ref count; multi-allelic sites skipped; per contig, from the last
//! variant to the first, each only if the reference still matches). The
//! assembly is streamed (only the contig names and lengths are kept in
//! memory).
//!
//! freebayes calls each contig on its own whatever its group, but the QUAL
//! and some INFO values (`LEN`) of its records change with anything else it
//! loads (other targets, the FASTA, the BAM header): reproducible for the
//! same inputs, so they depend on the grouping, i.e. the number of threads.
//! The calls themselves (positions, alleles, read counts), and so the
//! corrections, didn't change in the tests (fixed `minibwa map -K`).
//!
//! Polypolish (option `--polisher polypolish-pypolca`): every placement of
//! each read file mapped separately (`bwa mem -a` in Polypolish's
//! instructions; here `minibwa map -N 1000 --outn=1000 --outs=0 -p 0`, close
//! to it), `polypolish filter`, `polypolish polish`; its
//! output is then polished as above.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write as _};
use std::sync::{Condvar, Mutex};

use anyhow::{Context, Result, bail, ensure};
use opera_ms_core::bench::StepRecorder;
use opera_ms_core::parallel::run_parallel;
use opera_ms_core::runner::{Cmd, Output, Pipeline};

use crate::coverage::{BWA_BATCH_BASES, minibwa_index_args};

/// The polishing method (`--polisher`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Polisher {
    /// POLCA's method (pypolca), parallel; the default.
    Pypolca,
    /// Polypolish, then POLCA's method.
    PolypolishPypolca,
}

impl Polisher {
    pub fn name(self) -> &'static str {
        match self {
            Polisher::Pypolca => "pypolca",
            Polisher::PolypolishPypolca => "polypolish-pypolca",
        }
    }
}

/// freebayes groups per thread (load balancing).
const GROUPS_PER_THREAD: usize = 4;

/// pypolca `--careful`: minimum alt allele count and alt / ref ratio.
const MIN_ALT: u64 = 4;
const MIN_RATIO: u64 = 3;

pub struct Args<'a> {
    /// Working directory (created, emptied of its temporary files at the end).
    pub dir: &'a str,
    /// The contigs to polish (FASTA).
    pub contigs: &'a str,
    pub read1: &'a str,
    pub read2: &'a str,
    pub nproc: usize,
    pub polisher: Polisher,
    /// Tool directories, with a trailing slash.
    pub minibwa_dir: &'a str,
    pub samtools_dir: &'a str,
    pub freebayes_dir: &'a str,
    pub polypolish_dir: &'a str,
    /// `--keep-intermediate`: keep the alignments (`assembly.bam`), the
    /// assembly they are on, and the per-group files (contigs, alignments,
    /// their indexes, targets and variants).
    pub keep_intermediate: bool,
    /// `--polishing-memory`: the memory (GB) the freebayes jobs running at
    /// once may use (see `MemoryBudget`); `None`: one per thread.
    pub polishing_memory_gb: Option<f64>,
    /// `--low-memory`: see `minibwa_index_args`.
    pub low_memory: bool,
}

/// minibwa's index files of `asm` (`<asm>.l2b`, `<asm>.mbw`).
fn index_files(asm: &str) -> [String; 2] {
    [format!("{asm}.l2b"), format!("{asm}.mbw")]
}

fn minibwa_index(rec: &StepRecorder<'_>, a: &Args<'_>, asm: &str, err: Output) -> Result<()> {
    let n = a.nproc.max(1).to_string();
    run(
        rec,
        Pipeline::new(
            Cmd::new(format!("{}minibwa", a.minibwa_dir)).args(minibwa_index_args(
                asm,
                asm,
                &n,
                a.low_memory,
            )),
        )
        .stdout(Output::Null)
        .stderr(err),
        "minibwa index (polishing)",
    )
}

/// What the polishing did, for the log.
#[derive(Debug, Default)]
pub struct Summary {
    pub variants: usize,
    pub applied: usize,
}

fn read(path: &str) -> Result<String> {
    fs::read_to_string(path).with_context(|| format!("cannot read {path}"))
}

fn write(path: &str, text: &str) -> Result<()> {
    fs::write(path, text).with_context(|| format!("cannot write {path}"))
}

fn remove(path: &str) -> Result<()> {
    match fs::remove_file(path) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
            Err(e).with_context(|| format!("cannot remove {path}"))
        }
        _ => Ok(()),
    }
}

fn run(rec: &StepRecorder<'_>, pipeline: Pipeline, what: &str) -> Result<()> {
    let report = pipeline
        .run()
        .with_context(|| format!("Error during {what}"))?;
    rec.record(&report);
    Ok(())
}

/// Polishes `a.contigs` into `out` (FASTA).
pub fn polish(rec: &StepRecorder<'_>, a: &Args<'_>, out: &str) -> Result<Summary> {
    fs::create_dir_all(a.dir).with_context(|| format!("cannot create {}", a.dir))?;
    let input = match a.polisher {
        Polisher::Pypolca => a.contigs.to_string(),
        Polisher::PolypolishPypolca => polypolish(rec, a)?,
    };
    pypolca(rec, a, &input, out)
}

/// Polypolish: returns the path of its polished assembly.
fn polypolish(rec: &StepRecorder<'_>, a: &Args<'_>) -> Result<String> {
    let d = a.dir;
    let asm = format!("{d}/polypolish_input.fa");
    fs::copy(a.contigs, &asm).with_context(|| format!("cannot copy {}", a.contigs))?;
    let n = a.nproc.max(1).to_string();
    let err = |name: &str| Output::File(format!("{d}/{name}.err").into());
    minibwa_index(rec, a, &asm, err("polypolish_minibwa_index"))?;
    // every placement, each read file on its own, as Polypolish needs
    for (reads, sam) in [(a.read1, "r1.sam"), (a.read2, "r2.sam")] {
        run(
            rec,
            Pipeline::new(Cmd::new(format!("{}minibwa", a.minibwa_dir)).args([
                "map",
                "-x",
                "sr",
                "-P",
                "-N",
                "1000",
                "--outn=1000",
                "--outs=0",
                "-p",
                "0",
                "-t",
                &n,
                "-K",
                BWA_BATCH_BASES,
                &asm,
                reads,
            ]))
            .stdout(Output::File(format!("{d}/{sam}").into()))
            .stderr(err("polypolish_minibwa")),
            "minibwa map (Polypolish)",
        )?;
    }
    let polypolish = format!("{}polypolish", a.polypolish_dir);
    run(
        rec,
        Pipeline::new(Cmd::new(&polypolish).args([
            "filter",
            "--in1",
            &format!("{d}/r1.sam"),
            "--in2",
            &format!("{d}/r2.sam"),
            "--out1",
            &format!("{d}/f1.sam"),
            "--out2",
            &format!("{d}/f2.sam"),
        ]))
        .stdout(Output::Null)
        .stderr(err("polypolish_filter")),
        "polypolish filter",
    )?;
    let out = format!("{d}/polypolish.fasta");
    run(
        rec,
        Pipeline::new(Cmd::new(&polypolish).args([
            "polish",
            &asm,
            &format!("{d}/f1.sam"),
            &format!("{d}/f2.sam"),
        ]))
        .stdout(Output::File(out.clone().into()))
        .stderr(err("polypolish_polish")),
        "polypolish polish",
    )?;
    for name in ["r1.sam", "r2.sam", "f1.sam", "f2.sam"] {
        remove(&format!("{d}/{name}"))?;
    }
    remove(&asm)?;
    for path in index_files(&asm) {
        remove(&path)?;
    }
    Ok(out)
}

/// The contigs to polish, in order: names (the first word of the header,
/// as pypolca reads them) and lengths. Their sequences stay on disk (a
/// large assembly is tens of GB).
struct Contigs {
    names: Vec<String>,
    lengths: Vec<usize>,
}

/// Copies the FASTA `input` to `asm`, streamed, with one sequence line
/// per contig named by the first word of its header (lines before the
/// first header dropped, trailing whitespace of the sequence lines
/// removed).
fn single_line_fasta(input: &str, asm: &str) -> Result<Contigs> {
    let file = File::open(input).with_context(|| format!("cannot read {input}"))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let file = File::create(asm).with_context(|| format!("cannot write {asm}"))?;
    let mut out = BufWriter::with_capacity(1 << 20, file);
    let mut contigs = Contigs {
        names: Vec::new(),
        lengths: Vec::new(),
    };
    let mut line = Vec::new();
    let write_err = || format!("cannot write {asm}");
    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .with_context(|| format!("cannot read {input}"))?;
        if n == 0 {
            break;
        }
        let text =
            std::str::from_utf8(&line).with_context(|| format!("{input} is not UTF-8 text"))?;
        let text = text.strip_suffix('\n').unwrap_or(text);
        let text = text.strip_suffix('\r').unwrap_or(text);
        if let Some(header) = text.strip_prefix('>') {
            if !contigs.names.is_empty() {
                out.write_all(b"\n").with_context(write_err)?;
            }
            let name = header.split_whitespace().next().unwrap_or("");
            writeln!(out, ">{name}").with_context(write_err)?;
            contigs.names.push(name.to_string());
            contigs.lengths.push(0);
        } else if let Some(length) = contigs.lengths.last_mut() {
            let seq = text.trim_end();
            out.write_all(seq.as_bytes()).with_context(write_err)?;
            *length += seq.len();
        }
    }
    if !contigs.names.is_empty() {
        out.write_all(b"\n").with_context(write_err)?;
    }
    out.flush().with_context(write_err)?;
    Ok(contigs)
}

/// The contigs of a FASTA file written by [`single_line_fasta`], one at a
/// time: (header line, sequence line), with their newlines.
struct AsmReader {
    reader: BufReader<File>,
    path: String,
}

impl AsmReader {
    fn open(path: &str) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("cannot read {path}"))?;
        Ok(Self {
            reader: BufReader::with_capacity(1 << 20, file),
            path: path.to_string(),
        })
    }

    /// The next contig into `header` and `seq`; false at the end.
    fn next(&mut self, header: &mut String, seq: &mut String) -> Result<bool> {
        header.clear();
        seq.clear();
        let ctx = || format!("cannot read {}", self.path);
        if self.reader.read_line(header).with_context(ctx)? == 0 {
            return Ok(false);
        }
        self.reader.read_line(seq).with_context(ctx)?;
        ensure!(
            header.starts_with('>') && seq.ends_with('\n'),
            "{}: unexpected format",
            self.path
        );
        Ok(true)
    }
}

/// Contig indices in `groups` groups of similar total length (longest
/// first, each to the currently lightest group; ties by index):
/// deterministic.
fn group_contigs(lengths: &[usize], groups: usize) -> Vec<Vec<usize>> {
    let groups = groups.max(1).min(lengths.len().max(1));
    let mut order: Vec<usize> = (0..lengths.len()).collect();
    order.sort_by(|&x, &y| lengths[y].cmp(&lengths[x]).then(x.cmp(&y)));
    let mut out: Vec<(usize, Vec<usize>)> = vec![(0, Vec::new()); groups];
    for i in order {
        let lightest = (0..groups).min_by_key(|&g| (out[g].0, g)).unwrap_or(0);
        out[lightest].0 += lengths[i];
        out[lightest].1.push(i);
    }
    out.into_iter()
        .map(|(_, mut g)| {
            g.sort_unstable();
            g
        })
        .filter(|g| !g.is_empty())
        .collect()
}

/// The files of a freebayes group in the polishing directory `d`.
struct GroupFiles {
    bed: String,
    fasta: String,
    bam: String,
    vcf: String,
}

impl GroupFiles {
    fn new(d: &str, g: usize) -> Self {
        Self {
            bed: format!("{d}/group_{g}.bed"),
            fasta: format!("{d}/group_{g}.fa"),
            bam: format!("{d}/group_{g}.bam"),
            vcf: format!("{d}/group_{g}.vcf"),
        }
    }

    /// The group's inputs and their indexes (not the targets and variants).
    fn inputs(&self) -> [String; 4] {
        [
            self.fasta.clone(),
            format!("{}.fai", self.fasta),
            self.bam.clone(),
            format!("{}.bai", self.bam),
        ]
    }
}

/// Each group's contigs (`group_<g>.fa`) and targets (`group_<g>.bed`,
/// whole contigs), from `asm` in one pass.
fn write_group_files(asm: &str, group_of: &[usize], files: &[GroupFiles]) -> Result<()> {
    let mut fastas = files
        .iter()
        .map(|f| {
            File::create(&f.fasta)
                .map(|file| BufWriter::with_capacity(256 << 10, file))
                .with_context(|| format!("cannot write {}", f.fasta))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut beds = vec![String::new(); files.len()];
    let mut reader = AsmReader::open(asm)?;
    let (mut header, mut seq) = (String::new(), String::new());
    let mut i = 0;
    while reader.next(&mut header, &mut seq)? {
        let g = *group_of.get(i).context("more contigs than expected")?;
        fastas[g]
            .write_all(header.as_bytes())
            .and_then(|()| fastas[g].write_all(seq.as_bytes()))
            .with_context(|| format!("cannot write {}", files[g].fasta))?;
        let _ = writeln!(beds[g], "{}\t0\t{}", header[1..].trim_end(), seq.len() - 1);
        i += 1;
    }
    for (g, f) in files.iter().enumerate() {
        fastas[g]
            .flush()
            .with_context(|| format!("cannot write {}", f.fasta))?;
        write(&f.bed, &beds[g])?;
    }
    Ok(())
}

/// `--polishing-memory`: the freebayes jobs start only while the memory
/// they may use stays within the limit. A job is counted as the largest
/// peak of the jobs ended so far plus 25 % (the whole limit before the
/// first one ends: the largest group runs first, alone); a job always
/// starts when none runs.
struct MemoryBudget {
    limit_kb: u64,
    state: Mutex<BudgetState>,
    changed: Condvar,
}

#[derive(Default)]
struct BudgetState {
    reserved_kb: u64,
    running: usize,
    largest_kb: u64,
    /// The most jobs that ran at once (for the log).
    most_running: usize,
}

/// A job's share of the budget, given back when dropped.
struct Permit<'a> {
    budget: &'a MemoryBudget,
    reserved_kb: u64,
    peak_kb: u64,
}

impl MemoryBudget {
    fn new(limit_gb: f64) -> Self {
        Self {
            limit_kb: (limit_gb * 1024.0 * 1024.0) as u64,
            state: Mutex::new(BudgetState::default()),
            changed: Condvar::new(),
        }
    }

    fn acquire(&self) -> Permit<'_> {
        let mut s = self.state.lock().unwrap_or_else(|e| e.into_inner());
        loop {
            let need = if s.largest_kb > 0 {
                s.largest_kb + s.largest_kb / 4
            } else {
                self.limit_kb
            };
            if s.running == 0 || s.reserved_kb + need <= self.limit_kb {
                s.reserved_kb += need;
                s.running += 1;
                s.most_running = s.most_running.max(s.running);
                return Permit {
                    budget: self,
                    reserved_kb: need,
                    peak_kb: 0,
                };
            }
            s = self.changed.wait(s).unwrap_or_else(|e| e.into_inner());
        }
    }
}

impl Drop for Permit<'_> {
    fn drop(&mut self) {
        let mut s = self.budget.state.lock().unwrap_or_else(|e| e.into_inner());
        s.reserved_kb -= self.reserved_kb;
        s.running -= 1;
        s.largest_kb = s.largest_kb.max(self.peak_kb);
        drop(s);
        self.budget.changed.notify_all();
    }
}

/// POLCA's method on `input`, the polished contigs written to `out`.
fn pypolca(rec: &StepRecorder<'_>, a: &Args<'_>, input: &str, out: &str) -> Result<Summary> {
    let d = a.dir;
    let asm = format!("{d}/assembly.fa");
    // one sequence line per contig, names = first word (as pypolca reads them)
    let contigs = single_line_fasta(input, &asm)?;
    if contigs.names.is_empty() {
        bail!("{input}: no contig to polish");
    }
    let n = a.nproc.max(1).to_string();
    let err = |name: &str| Output::File(format!("{d}/{name}.err").into());
    minibwa_index(rec, a, &asm, err("minibwa_index"))?;
    let bam = format!("{d}/assembly.bam");
    run(
        rec,
        // paired-end mapping of the two read files
        Pipeline::new(Cmd::new(format!("{}minibwa", a.minibwa_dir)).args([
            "map",
            "-x",
            "sr",
            "-t",
            &n,
            "-K",
            BWA_BATCH_BASES,
            &asm,
            a.read1,
            a.read2,
        ]))
        .pipe(
            Cmd::new(format!("{}samtools", a.samtools_dir))
                .args(["sort", "-@", &n, "-o", &bam, "-"]),
        )
        .stdout(Output::Null)
        .stderr(err("minibwa")),
        "minibwa map | samtools sort (polishing)",
    )?;
    for path in index_files(&asm) {
        remove(&path)?;
    }

    // freebayes, one per group of contigs, in parallel; each on its own
    // contigs and alignments (`bam_split`): a freebayes on the whole
    // assembly loads its header and indexes first (13.7 GB on 10M contigs)
    let lengths = &contigs.lengths;
    // more groups than threads, the largest started first: the time of a
    // group depends on its coverage and variants, not only its length, so
    // finer groups balance the threads better (the calls don't change:
    // freebayes calls each contig on its own)
    let groups = group_contigs(lengths, GROUPS_PER_THREAD * a.nproc.max(1));
    let mut group_of = vec![0; lengths.len()];
    for (g, members) in groups.iter().enumerate() {
        for &i in members {
            group_of[i] = g;
        }
    }
    let files: Vec<GroupFiles> = (0..groups.len()).map(|g| GroupFiles::new(d, g)).collect();
    write_group_files(&asm, &group_of, &files)?;
    let bams: Vec<String> = files.iter().map(|f| f.bam.clone()).collect();
    // the BAM lists the contigs in the assembly's order: no name lookup
    // unless it doesn't
    let mut next = 0;
    let mut index: Option<HashMap<&str, usize>> = None;
    let names = &contigs.names;
    let stats = crate::bam_split::split_bam(
        &bam,
        |name| {
            if index.is_none() && names.get(next).is_some_and(|n| n == name) {
                next += 1;
                return Some(group_of[next - 1]);
            }
            let index = index.get_or_insert_with(|| {
                names
                    .iter()
                    .enumerate()
                    .rev()
                    .map(|(i, n)| (n.as_str(), i))
                    .collect()
            });
            index.get(name).map(|&i| group_of[i])
        },
        &bams,
        a.nproc.max(1),
    )
    .with_context(|| format!("cannot split {bam} by contig group"))?;
    opera_ms_core::log::file_only(&format!(
        " *** polishing: {} contigs in {} groups; {} alignments ({} with their mate in another \
         group, {} unplaced dropped)",
        names.len(),
        groups.len(),
        stats.records,
        stats.mates_elsewhere,
        stats.unplaced
    ));
    if !a.keep_intermediate {
        remove(&bam)?;
    }

    let budget = a.polishing_memory_gb.map(MemoryBudget::new);
    let samtools = format!("{}samtools", a.samtools_dir);
    let freebayes = format!("{}freebayes", a.freebayes_dir);
    let mut jobs = Vec::new();
    let mut order: Vec<usize> = (0..groups.len()).collect();
    let group_length = |g: usize| groups[g].iter().map(|&i| lengths[i]).sum::<usize>();
    order.sort_by_key(|&g| (std::cmp::Reverse(group_length(g)), g));
    for g in order {
        let f = &files[g];
        let group_err = Output::File(format!("{d}/group_{g}.freebayes.err").into());
        let index_fasta = Pipeline::new(Cmd::new(&samtools).args(["faidx", &f.fasta]))
            .stdout(Output::Null)
            .stderr(group_err.clone());
        let index_bam = Pipeline::new(Cmd::new(&samtools).args(["index", &f.bam]))
            .stdout(Output::Null)
            .stderr(group_err.clone());
        let call = Pipeline::new(Cmd::new(&freebayes).args([
            "-m",
            "0",
            "--min-coverage",
            "3",
            "-R",
            "0",
            "-p",
            "1",
            "-F",
            "0.2",
            "-E",
            "0",
            "-b",
            &f.bam,
            "-f",
            &f.fasta,
            "-t",
            &f.bed,
            "-v",
            &f.vcf,
        ]))
        .stdout(Output::Null)
        .stderr(group_err);
        let budget = budget.as_ref();
        let keep = a.keep_intermediate;
        jobs.push(move || -> Result<()> {
            let mut permit = budget.map(MemoryBudget::acquire);
            for pipeline in [index_fasta, index_bam, call] {
                let report = pipeline.run()?;
                rec.record(&report);
                if let (Some(permit), Some(kb)) = (permit.as_mut(), report.peak_kb()) {
                    permit.peak_kb = permit.peak_kb.max(kb);
                }
            }
            drop(permit);
            if !keep {
                for path in f.inputs() {
                    remove(&path)?;
                }
            }
            Ok(())
        });
    }
    run_parallel(jobs, a.nproc.max(1))
        .map_err(|e| anyhow::anyhow!("Error during freebayes: {e}"))?;
    if let (Some(budget), Some(gb)) = (&budget, a.polishing_memory_gb) {
        let s = budget.state.lock().unwrap_or_else(|e| e.into_inner());
        opera_ms_core::log::file_only(&format!(
            " *** polishing: --polishing-memory {gb} GB: at most {} of {} freebayes jobs at \
             once (largest job: {} MB)",
            s.most_running,
            a.nproc.max(1),
            s.largest_kb / 1024
        ));
    }

    // the variant lines of every group, by contig (each contig is in one
    // group, its variants in position order)
    let mut variants: HashMap<String, Vec<String>> = HashMap::new();
    for f in &files {
        let vcf = read(&f.vcf)?;
        for line in vcf.lines().filter(|l| !l.starts_with('#') && !l.is_empty()) {
            let contig = line.split('\t').next().unwrap_or("").to_string();
            variants.entry(contig).or_default().push(line.to_string());
        }
    }
    // the corrections, contig by contig in the assembly's order
    let mut summary = Summary::default();
    let vcf_path = format!("{d}/polishing.vcf");
    let tmp = format!("{out}.tmp");
    let open = |path: &str| {
        File::create(path)
            .map(|f| BufWriter::with_capacity(1 << 20, f))
            .with_context(|| format!("cannot write {path}"))
    };
    let (mut vcf_all, mut polished) = (open(&vcf_path)?, open(&tmp)?);
    let mut reader = AsmReader::open(&asm)?;
    let (mut header, mut seq) = (String::new(), String::new());
    for name in names {
        ensure!(
            reader.next(&mut header, &mut seq)?,
            "{asm}: fewer contigs than expected"
        );
        let lines = variants.remove(name).unwrap_or_default();
        for l in &lines {
            writeln!(vcf_all, "{l}").with_context(|| format!("cannot write {vcf_path}"))?;
        }
        summary.variants += lines.len();
        let (fixed, applied) = apply_variants(seq.trim_end_matches('\n'), &lines);
        summary.applied += applied;
        writeln!(polished, ">{name}\n{fixed}").with_context(|| format!("cannot write {tmp}"))?;
    }
    // keep the variants (small), remove the rest
    vcf_all
        .flush()
        .with_context(|| format!("cannot write {vcf_path}"))?;
    polished
        .flush()
        .with_context(|| format!("cannot write {tmp}"))?;
    drop((vcf_all, polished));
    fs::rename(&tmp, out).with_context(|| format!("cannot write {out}"))?;
    if !a.keep_intermediate {
        for f in &files {
            remove(&f.bed)?;
            remove(&f.vcf)?;
        }
        remove(&asm)?;
    }
    if input != a.contigs {
        remove(input)?;
    }
    Ok(summary)
}

/// A sample field of a VCF line, by its FORMAT name.
fn sample_field<'a>(fields: &[&'a str], key: &str) -> Option<&'a str> {
    let format = fields.get(8)?.split(':');
    let values: Vec<&str> = fields.get(9)?.split(':').collect();
    format
        .enumerate()
        .find(|(_, k)| *k == key)
        .and_then(|(i, _)| values.get(i).copied())
}

/// pypolca's `fix_consensus_from_vcf` for one contig (`--careful`): the
/// supported single-allele variants, applied from the last to the first,
/// each only if the sequence at its position still matches its reference
/// allele (pypolca's test: a sequence with a base in `acgtnACGTN` that
/// differs, case-insensitively). Returns the sequence and the number of
/// variants applied.
fn apply_variants(seq: &str, lines: &[String]) -> (String, usize) {
    let mut fixes: Vec<(usize, &str, &str)> = Vec::new();
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 10 || f[4].contains(',') {
            continue;
        }
        let count = |key: &str| {
            sample_field(&f, key)
                .and_then(|v| v.parse::<u64>().ok())
                .unwrap_or(0)
        };
        let (ref_count, alt_count) = (count("RO"), count("AO"));
        if alt_count < MIN_ALT || alt_count < MIN_RATIO * ref_count {
            continue;
        }
        let Ok(pos) = f[1].parse::<usize>() else {
            continue;
        };
        if pos == 0 {
            continue;
        }
        fixes.push((pos, f[3], f[4]));
    }
    let mut out = seq.to_string();
    let mut applied = 0;
    for &(pos, reference, alt) in fixes.iter().rev() {
        let start = (pos - 1).min(out.len());
        let end = (start + reference.len()).min(out.len());
        let original = &out[start..end];
        let mismatch = original.bytes().any(|c| b"acgtnACGTN".contains(&c))
            && !original.eq_ignore_ascii_case(reference);
        if mismatch {
            continue;
        }
        out.replace_range(start..end, alt);
        applied += 1;
    }
    (out, applied)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vcf(contig: &str, pos: usize, r: &str, a: &str, ro: u64, ao: u64) -> String {
        format!(
            "{contig}\t{pos}\t.\t{r}\t{a}\t1\t.\t.\tGT:DP:AD:RO:QR:AO:QA:GL\t1:9:{ro},{ao}:{ro}:0:{ao}:0:0"
        )
    }

    #[test]
    fn variants_applied_with_careful_thresholds() {
        let seq = "ACGTACGTAC";
        let lines = vec![
            vcf("c", 2, "C", "T", 0, 5),   // applied
            vcf("c", 4, "T", "TT", 1, 3),  // alt < 4: skipped
            vcf("c", 6, "C", "G", 2, 5),   // 5 < 3 x 2: skipped
            vcf("c", 8, "T", "G,A", 0, 9), // multi-allelic: skipped
            vcf("c", 9, "AC", "A", 0, 10), // deletion, applied
            vcf("c", 3, "T", "A", 0, 10),  // reference doesn't match: skipped
        ];
        let (fixed, applied) = apply_variants(seq, &lines);
        assert_eq!(fixed, "ATGTACGTA");
        assert_eq!(applied, 2);
    }

    #[test]
    fn groups_are_balanced_and_deterministic() {
        let g = group_contigs(&[100, 10, 60, 50, 5], 2);
        // 100 -> g0, 60 -> g1, 50 -> g1 (110), 10 -> g0 (110), 5 -> g0 (tie)
        assert_eq!(g, vec![vec![0, 1, 4], vec![2, 3]]);
        assert_eq!(group_contigs(&[7], 4), vec![vec![0]]);
    }

    #[test]
    fn fasta_names_are_the_first_word_one_line_per_contig() {
        let dir = tempfile::tempdir().unwrap();
        let (input, asm) = (dir.path().join("in.fa"), dir.path().join("asm.fa"));
        fs::write(&input, "junk\n>a x\nAC \r\nGT\n>b\r\nTT\n>e\n").unwrap();
        let (i, s) = (input.to_str().unwrap(), asm.to_str().unwrap());
        let c = single_line_fasta(i, s).unwrap();
        assert_eq!(c.names, ["a", "b", "e"]);
        assert_eq!(c.lengths, [4, 2, 0]);
        assert_eq!(
            fs::read_to_string(&asm).unwrap(),
            ">a\nACGT\n>b\nTT\n>e\n\n"
        );
        let mut r = AsmReader::open(s).unwrap();
        let (mut h, mut q) = (String::new(), String::new());
        assert!(r.next(&mut h, &mut q).unwrap());
        assert_eq!((h.as_str(), q.as_str()), (">a\n", "ACGT\n"));
        assert!(r.next(&mut h, &mut q).unwrap() && r.next(&mut h, &mut q).unwrap());
        assert_eq!((h.as_str(), q.as_str()), (">e\n", "\n"));
        assert!(!r.next(&mut h, &mut q).unwrap());
    }

    #[test]
    fn group_files_in_assembly_order() {
        let dir = tempfile::tempdir().unwrap();
        let asm = dir.path().join("asm.fa");
        fs::write(&asm, ">a\nACGT\n>b\nTT\n>c\nG\n").unwrap();
        let d = dir.path().to_str().unwrap();
        let files = vec![GroupFiles::new(d, 0), GroupFiles::new(d, 1)];
        write_group_files(asm.to_str().unwrap(), &[1, 0, 1], &files).unwrap();
        let read = |p: &str| fs::read_to_string(p).unwrap();
        assert_eq!(read(&files[0].fasta), ">b\nTT\n");
        assert_eq!(read(&files[1].fasta), ">a\nACGT\n>c\nG\n");
        assert_eq!(read(&files[1].bed), "a\t0\t4\nc\t0\t1\n");
    }

    #[test]
    fn memory_budget_waits_for_room() {
        let budget = MemoryBudget::new(1.0); // 1048576 kB
        // nothing known yet: the first job takes the whole budget
        let mut first = budget.acquire();
        assert_eq!(first.reserved_kb, 1 << 20);
        first.peak_kb = 300_000;
        drop(first);
        // then 375,000 kB per job: two fit, not three
        let a = budget.acquire();
        let b = budget.acquire();
        assert_eq!(a.reserved_kb + b.reserved_kb, 750_000);
        let s = budget.state.lock().unwrap();
        assert!(s.reserved_kb + 375_000 > budget.limit_kb);
        drop(s);
        // a third waits until one ends
        std::thread::scope(|scope| {
            let waiter = scope.spawn(|| budget.acquire().reserved_kb);
            std::thread::sleep(std::time::Duration::from_millis(50));
            assert!(!waiter.is_finished());
            drop(a);
            assert_eq!(waiter.join().unwrap(), 375_000);
        });
        drop(b);
    }
}
