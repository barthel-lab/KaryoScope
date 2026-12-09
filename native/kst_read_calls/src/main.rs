//! kst_read_calls: reduce the two .kst tracks of one read set to per-read chains of cytoband segments.
//!
//! `karyoscope annotate --format kst` on reads writes one row per run of k-mer positions per read. A
//! karyotype from reads needs far less: for each read, the few long runs of one cytoband label, in read
//! order, each with the strand it was read on. This tool makes that in one pass, without decoding either
//! track to text on disk.
//!
//! It reads the two tracks through the karyozip library:
//!   * the cytoband track SMOOTHED, by `karyozip::smooth::run` -- the very function behind
//!     `karyozip decompress -d features.tsv --set cytoband --smooth --hier hierarchy.tsv`, with the CLI's
//!     defaults (max gap 1000, no chunking, not --v1), on the CLI's rayon pool. Its output is BED text in
//!     memory buffers, handed over a channel and split here (no process, no pipe);
//!   * the strand track RAW, row by row through `Reader::next_row` (label ids, no text at all),
//! and merges them by read rank (the leading digits of the read name, the order annotate wrote them in):
//!   calls   rank<TAB>label:s,label:s,...   per read with >= 1 segment, in read order
//!   counts  label<TAB>k-mer positions      over every row of the smoothed cytoband track
//! A segment is a run of one label of >= --min-seg positions whose label matches ^([0-9]+|X|Y)[pq]; a later
//! qualifying run of the same label as the last segment (even past non-qualifying runs) extends it. Its
//! strand comes from the strand runs of the same rank overlapping it: p/m positions plus/minus inside;
//! x if p>=MINSTR and m>=MINSTR, + if p>=MINSTR and 4m<p, - if m>=MINSTR and 4p<m, else '.'.
//!
//! --max-rows N reads only the first N rows of EACH track (for a quick look at a large sample).
//!
//! --segments FILE[.gz] also writes, per read with >= 1 segment and in the same order and ranks as --calls,
//!   rank<TAB>label:start-end:p:m:b:n,...   one item per segment of the calls line
//! p / m / b / n = k-mer positions inside the segment that the strand track labels plus / minus / both / novel.
//! It holds everything the strand call is made from, so a new strand rule (or a question about both-strand
//! k-mers) is a pass over this file instead of a new decode of both tracks.

use karyozip::reader::{Names, ReadOpts, Reader};
use std::collections::HashMap;
use std::io::Write;
use std::process::{Command, Stdio};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

struct Args {
    cyto: String,
    strand: String,
    features: String,
    hier: String,
    set: String,
    min_seg: u64,
    min_strand: u64,
    threads: usize,
    counts: String,
    calls: String,
    max_rows: u64,
    segments: String,
}

fn usage() -> ! {
    eprintln!(
        "usage: kst_read_calls --cyto CYTO.kst --strand STRAND.kst --features features.tsv --hier hierarchy.tsv \
         --counts OUT.band_counts.tsv --calls OUT.read_calls.tsv[.gz] [--set cytoband] [--min-seg 20] \
         [--min-strand 3] [--threads N] [--max-rows N] [--segments OUT.read_segments.tsv[.gz]]\n\
         --calls / --segments ending in .gz are written through `bgzip -@ THREADS` (bgzip on PATH)"
    );
    std::process::exit(2)
}

fn die(msg: &str) -> ! {
    eprintln!("kst_read_calls: {msg}");
    std::process::exit(1)
}

fn parse_args() -> Args {
    let mut a = Args {
        cyto: String::new(), strand: String::new(), features: String::new(), hier: String::new(),
        set: "cytoband".into(), min_seg: 20, min_strand: 3, threads: 8, counts: String::new(),
        calls: String::new(), max_rows: 0, segments: String::new(),
    };
    let av: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < av.len() {
        let k = av[i].as_str();
        if k == "-h" || k == "--help" { usage(); }
        let v = av.get(i + 1).cloned().unwrap_or_else(|| usage());
        let num = |v: &str| v.parse::<u64>().unwrap_or_else(|_| die(&format!("{k} needs a number")));
        match k {
            "--cyto" => a.cyto = v,
            "--strand" => a.strand = v,
            "--features" => a.features = v,
            "--hier" => a.hier = v,
            "--set" => a.set = v,
            "--min-seg" => a.min_seg = num(&v),
            "--min-strand" => a.min_strand = num(&v),
            "--threads" | "-t" => a.threads = num(&v).max(1) as usize,
            "--counts" => a.counts = v,
            "--calls" => a.calls = v,
            "--max-rows" => a.max_rows = num(&v),
            "--segments" => a.segments = v,
            _ => usage(),
        }
        i += 2;
    }
    if a.cyto.is_empty() || a.strand.is_empty() || a.features.is_empty() || a.hier.is_empty()
        || a.counts.is_empty() || a.calls.is_empty() { usage(); }
    a
}

/// The rank of a read name: its leading decimal digits, 0 when there are none
#[inline]
fn rank_of(name: &[u8]) -> u64 {
    let mut v = 0u64;
    for &c in name {
        if !c.is_ascii_digit() { break; }
        v = v.wrapping_mul(10).wrapping_add((c - b'0') as u64);
    }
    v
}

/// ^([0-9]+|X|Y)[pq]
fn is_arm_band(l: &[u8]) -> bool {
    match l.first() {
        Some(b'X') | Some(b'Y') => matches!(l.get(1), Some(b'p') | Some(b'q')),
        Some(c) if c.is_ascii_digit() => {
            let d = l.iter().take_while(|c| c.is_ascii_digit()).count();
            matches!(l.get(d), Some(b'p') | Some(b'q'))
        }
        _ => false,
    }
}

#[inline]
fn parse_u64(b: &[u8]) -> u64 {
    let mut v = 0u64;
    for &c in b {
        if !c.is_ascii_digit() { die("a non-numeric coordinate in the smoothed cytoband track"); }
        v = v * 10 + (c - b'0') as u64;
    }
    v
}

/// The smoothed track's text, handed from the smoothing writer to the reduction. After the reduction
/// has stopped (--max-rows) the writer parks for good: the process exits under it, and a refused write
/// would make karyozip exit 1 first.
struct Sink(SyncSender<Vec<u8>>);
impl Write for Sink {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.0.send(b.to_vec()).is_err() { loop { std::thread::park(); } }
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> { Ok(()) }
}

/// One strand run: rank, start, end, 1 plus / 2 minus / 3 both / 4 novel / 0 anything else
#[derive(Clone, Copy)]
struct SRun { rk: u64, s: u64, e: u64, c: u8 }

fn strand_producer(path: String, max_rows: u64, tx: SyncSender<Vec<SRun>>) {
    let mut r = Reader::open_with(&path, &ReadOpts::default());
    let codes: Vec<u8> = r.labels().iter()
        .map(|l| match l.as_slice() { b"plus" => 1, b"minus" => 2, b"both" => 3, b"novel" => 4, _ => 0 }).collect();
    let names = if r.nreads > 0 { Some(r.names_shared()) } else { None };
    let mut s = r.rows();
    let mut batch = Vec::with_capacity(1 << 16);
    let mut n = 0u64;
    while let Some((ri, st, en, id)) = r.next_row(&mut s) {
        if max_rows > 0 && n == max_rows { break; }
        n += 1;
        let rk = match names.as_deref() {
            Some(Names::Ord) | None => ri,
            Some(Names::Int(v)) => v[ri as usize],
            Some(Names::Text(..)) => rank_of(&r.name_at(ri)),
        };
        // an empty label table prints ids as numbers: never "plus" or "minus"
        let c = codes.get(id as usize).copied().unwrap_or(0);
        batch.push(SRun { rk, s: st, e: en, c });
        if batch.len() == batch.capacity() {
            if tx.send(std::mem::replace(&mut batch, Vec::with_capacity(1 << 16))).is_err() { return; }
        }
    }
    let _ = tx.send(batch);
}

/// The strand stream with one row of lookahead
struct StrandStream { rx: Receiver<Vec<SRun>>, buf: Vec<SRun>, pos: usize, next: Option<SRun> }
impl StrandStream {
    fn advance(&mut self) {
        loop {
            if self.pos < self.buf.len() { self.next = Some(self.buf[self.pos]); self.pos += 1; return; }
            match self.rx.recv() {
                Ok(b) => { self.buf = b; self.pos = 0; }
                Err(_) => { self.next = None; return; }   // end of the strand track
            }
        }
    }
}

struct Reducer {
    min_seg: u64,
    min_strand: u64,
    labels: Vec<Vec<u8>>,
    qualifies: Vec<bool>,
    lab_ix: HashMap<Vec<u8>, u32>,
    tot: Vec<u64>,
    // the read being collected
    cur: Vec<u8>,
    have_cur: bool,
    segs: Vec<(u32, u64, u64)>,
    last: Option<u32>,
    // the strand side
    ss: StrandStream,
    started: bool,
    runs: Vec<SRun>,
    out: Box<dyn Write>,
    line: Vec<u8>,
    seg_out: Option<Box<dyn Write>>,
    seg_line: Vec<u8>,
    nrows: u64,
}

impl Reducer {
    fn label_id(&mut self, l: &[u8]) -> u32 {
        if let Some(&i) = self.lab_ix.get(l) { return i; }
        let i = self.labels.len() as u32;
        self.labels.push(l.to_vec());
        self.qualifies.push(is_arm_band(l));
        self.tot.push(0);
        self.lab_ix.insert(l.to_vec(), i);
        i
    }

    /// The strand runs of rank r
    fn load_strand(&mut self, r: u64) {
        self.runs.clear();
        if !self.started { self.started = true; self.ss.advance(); }
        while let Some(x) = self.ss.next { if x.rk < r { self.ss.advance(); } else { break; } }
        while let Some(x) = self.ss.next { if x.rk == r { self.runs.push(x); self.ss.advance(); } else { break; } }
    }

    /// k-mer positions inside [s, e) by strand code: [other, plus, minus, both, novel]
    fn tally(&self, s: u64, e: u64) -> [u64; 5] {
        let mut t = [0u64; 5];
        for x in &self.runs {
            let a = x.s.max(s);
            let b = x.e.min(e);
            if b > a { t[x.c as usize] += b - a; }
        }
        t
    }

    fn strand_rule(&self, t: &[u64; 5]) -> u8 {
        let (p, m) = (t[1], t[2]);
        let ms = self.min_strand;
        if p >= ms && m >= ms { b'x' }
        else if p >= ms && 4 * m < p { b'+' }
        else if m >= ms && 4 * p < m { b'-' }
        else { b'.' }
    }

    fn flush(&mut self) {
        if !self.have_cur || self.segs.is_empty() { return; }
        self.load_strand(rank_of(&self.cur));
        let mut line = std::mem::take(&mut self.line);
        line.clear();
        line.extend_from_slice(&self.cur);
        line.push(b'\t');
        let mut sl = std::mem::take(&mut self.seg_line);
        sl.clear();
        sl.extend_from_slice(&self.cur);
        sl.push(b'\t');
        for (k, &(l, s, e)) in self.segs.iter().enumerate() {
            let t = self.tally(s, e);
            if k > 0 { line.push(b','); sl.push(b','); }
            line.extend_from_slice(&self.labels[l as usize]);
            line.push(b':');
            line.push(self.strand_rule(&t));
            if self.seg_out.is_some() {
                sl.extend_from_slice(&self.labels[l as usize]);
                write!(sl, ":{s}-{e}:{}:{}:{}:{}", t[1], t[2], t[3], t[4]).unwrap();
            }
        }
        line.push(b'\n');
        sl.push(b'\n');
        self.out.write_all(&line).unwrap_or_else(|e| die(&format!("writing the calls: {e}")));
        if let Some(w) = self.seg_out.as_mut() {
            w.write_all(&sl).unwrap_or_else(|e| die(&format!("writing the segments: {e}")));
        }
        self.line = line;
        self.seg_line = sl;
    }

    #[inline]
    fn row(&mut self, name: &[u8], st: u64, en: u64, lab: &[u8]) {
        let l = self.label_id(lab);
        self.tot[l as usize] += en - st;
        if !self.have_cur || name != self.cur.as_slice() {
            self.flush();
            self.cur.clear(); self.cur.extend_from_slice(name); self.have_cur = true;
            self.segs.clear(); self.last = None;
        }
        if en - st >= self.min_seg && self.qualifies[l as usize] {
            if self.last == Some(l) { self.segs.last_mut().unwrap().2 = en; }
            else { self.segs.push((l, st, en)); self.last = Some(l); }
        }
    }

    /// One smoothed BED line (no newline). Returns false once --max-rows is reached
    #[inline]
    fn line(&mut self, ln: &[u8], max_rows: u64) -> bool {
        if max_rows > 0 && self.nrows == max_rows { return false; }
        self.nrows += 1;
        let mut it = ln.splitn(4, |&c| c == b'\t');
        let (Some(n), Some(s), Some(e), Some(l)) = (it.next(), it.next(), it.next(), it.next())
            else { die("a smoothed cytoband row without four columns") };
        self.row(n, parse_u64(s), parse_u64(e), l);
        true
    }
}

fn main() {
    let a = parse_args();
    // as the karyozip CLI: the codecs' OpenMP team and the rayon pool the smoother splits its reads over
    karyozip::ffi::pin_mmap_threshold();
    karyozip::ffi::omp_threads(a.threads);
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global().ok();

    // cytoband: smoothed by the library, as `decompress -d F --set S --smooth --hier H`
    let mut feats = karyozip::db::Feats::load(&a.features).unwrap_or_else(|e| die(e.message()));
    feats.load_hier(&a.hier).unwrap_or_else(|e| die(e.message()));
    let (ctx, crx) = sync_channel::<Vec<u8>>(64);
    let (cyto, hier, set) = (a.cyto.clone(), a.hier.clone(), a.set.clone());
    let cyto_th = std::thread::spawn(move || {
        let ro = ReadOpts { db: true, ..Default::default() };
        let mut sink = Sink(ctx);
        karyozip::smooth::run(&cyto, &hier, Some(set.as_bytes()), None, 0, 0, false, 1000, 0,
                              &ro, Some(&feats), &mut sink);
    });
    // strand: raw rows
    let (stx, srx) = sync_channel::<Vec<SRun>>(64);
    let (strand, mr) = (a.strand.clone(), a.max_rows);
    let strand_th = std::thread::spawn(move || strand_producer(strand, mr, stx));

    // the calls (and segments), through bgzip when asked for .gz
    let mut children = Vec::new();
    let mut open_out = |path: &str| -> Box<dyn Write> {
        let f = std::fs::File::create(path).unwrap_or_else(|e| die(&format!("{path}: {e}")));
        if path.ends_with(".gz") {
            let mut c = Command::new("bgzip").args(["-@", &a.threads.min(8).to_string(), "-c"])
                .stdin(Stdio::piped()).stdout(f).spawn()
                .unwrap_or_else(|e| die(&format!("cannot run bgzip: {e}")));
            let w = Box::new(std::io::BufWriter::with_capacity(1 << 20, c.stdin.take().unwrap()));
            children.push(c);
            w
        } else {
            Box::new(std::io::BufWriter::with_capacity(1 << 20, f))
        }
    };
    let out = open_out(&a.calls);
    let seg_out = if a.segments.is_empty() { None } else { Some(open_out(&a.segments)) };

    let mut red = Reducer {
        min_seg: a.min_seg, min_strand: a.min_strand, labels: Vec::new(), qualifies: Vec::new(),
        lab_ix: HashMap::new(), tot: Vec::new(), cur: Vec::new(), have_cur: false, segs: Vec::new(),
        last: None, ss: StrandStream { rx: srx, buf: Vec::new(), pos: 0, next: None }, started: false,
        runs: Vec::new(), out, line: Vec::new(), seg_out, seg_line: Vec::new(), nrows: 0,
    };
    let mut rem: Vec<u8> = Vec::new();
    'chunks: for chunk in crx.iter() {
        let mut p = 0usize;
        if !rem.is_empty() {   // a line split across two writes
            match memchr(&chunk, b'\n', 0) {
                Some(nl) => {
                    rem.extend_from_slice(&chunk[..nl]);
                    let ln = std::mem::take(&mut rem);
                    if !red.line(&ln, a.max_rows) { break 'chunks; }
                    p = nl + 1;
                }
                None => { rem.extend_from_slice(&chunk); continue; }
            }
        }
        while let Some(nl) = memchr(&chunk, b'\n', p) {
            if !red.line(&chunk[p..nl], a.max_rows) { break 'chunks; }
            p = nl + 1;
        }
        rem.extend_from_slice(&chunk[p..]);
    }
    if !rem.is_empty() && (a.max_rows == 0 || red.nrows < a.max_rows) {
        let ln = std::mem::take(&mut rem);
        red.line(&ln, a.max_rows);
    }
    red.flush();   // the last read
    let stopped_early = a.max_rows > 0;

    let mut counts = String::new();
    for (l, t) in red.labels.iter().zip(&red.tot) {
        counts.push_str(&String::from_utf8_lossy(l));
        counts.push('\t');
        counts.push_str(&t.to_string());
        counts.push('\n');
    }
    std::fs::write(&a.counts, counts).unwrap_or_else(|e| die(&format!("{}: {e}", a.counts)));
    let mut out = std::mem::replace(&mut red.out, Box::new(std::io::sink()));
    out.flush().unwrap_or_else(|e| die(&format!("writing the calls: {e}")));
    drop(out);
    if let Some(mut w) = red.seg_out.take() {
        w.flush().unwrap_or_else(|e| die(&format!("writing the segments: {e}")));
    }
    for mut c in children {
        let st = c.wait().unwrap_or_else(|e| die(&format!("bgzip: {e}")));
        if !st.success() { die("bgzip failed"); }
    }
    eprintln!("kst_read_calls: {} cytoband rows, {} labels", red.nrows, red.labels.len());
    if stopped_early {
        // the producers are cut off mid-track by design
        std::process::exit(0);
    }
    drop(red);
    cyto_th.join().unwrap_or_else(|_| die("the cytoband smoothing failed"));
    strand_th.join().unwrap_or_else(|_| die("the strand reader failed"));
}

#[inline]
fn memchr(h: &[u8], c: u8, from: usize) -> Option<usize> {
    h[from..].iter().position(|&x| x == c).map(|i| i + from)
}
