//! K-mers counted in memory, converted as a database of them would be, a table
//! at a time.

use std::io;

use super::words::{self, words_of};
use super::{About, Chunk, Convert, Format, Source};
use crate::table_wide::{HighKey, PackedCountsWide, unmix_lo};
use crate::{CountFilter, Counter, Counts, dispatch_wide};

/// A counter, of which every table is a chunk.
struct Counted {
    counter: Counter,
    most: u64,
}

impl Source for Counted {
    fn about(&self) -> About {
        About {
            k: self.counter.k,
            strand: self.counter.strand,
            kmers: self.counter.len() as u64,
            most: self.most,
            unique: true,
            ordered: false,
        }
    }

    fn chunks(&self) -> usize {
        match &self.counter.counts {
            Counts::Packed(counts) => counts.tables().len(),
            Counts::Wide(counts) => dispatch_wide!(counts, c => c.tables().len()),
            Counts::Bytes(counts) => counts.maps.len(),
        }
    }

    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        chunk.clear();
        let k = self.counter.k;
        match &self.counter.counts {
            Counts::Packed(counts) => {
                let (mixer, layout) = (counts.mixer(), counts.layout());
                let base = (index as u64) << layout.remainder_bits;
                for (remainder, count) in counts.tables()[index].iter() {
                    chunk.keys.push(mixer.unmix(base | remainder));
                    chunk.counts.push(count);
                }
            }
            Counts::Wide(counts) => dispatch_wide!(counts, c => read_wide(c, k, index, chunk)),
            Counts::Bytes(counts) => {
                let (n, mask) = (words_of(k), words::first_mask(k));
                for (kmer, &count) in &counts.maps[index] {
                    let at = chunk.keys.len();
                    chunk.keys.resize(at + n, 0);
                    for &base in kmer {
                        let code = u64::from(crate::DNA_BASES[usize::from(base)]);
                        words::shift_in(&mut chunk.keys[at..], code, mask);
                    }
                    chunk.counts.push(count);
                }
            }
        }
        Ok(())
    }
}

/// Make `chunk` the k-mers of a table of keys of 33 to 128 bases.
fn read_wide<H: HighKey>(counts: &PackedCountsWide<H>, k: usize, index: usize, chunk: &mut Chunk) {
    let n = words_of(k);
    let base = (index as u64) << counts.layout().l_rem_bits;
    for (remainder, hi, count) in counts.tables()[index].iter() {
        // The bits above the lowest 64, a number of little-endian words.
        let extra = hi.to_extra();
        for word in (0..n - 1).rev() {
            chunk.keys.push(u64::from_le_bytes(extra[8 * word..8 * word + 8].try_into().unwrap()));
        }
        chunk.keys.push(unmix_lo(hi, base | remainder));
        chunk.counts.push(count);
    }
}

/// Converts what has been counted, as [`Format::Merkat`]: a database of it
/// would hold the same.
///
/// ```no_run
/// # fn main() -> std::io::Result<()> {
/// use std::fs::File;
/// use std::io::BufWriter;
/// use merkat::{Convert, Counter, StrandMode};
/// let mut counter = Counter::new(31, StrandMode::Canonical).unwrap();
/// counter.add_file("reads.fastq.gz")?;
/// let kff = BufWriter::new(File::create("counts.kff")?);
/// Convert::from(counter).write_kff(kff)?;
/// # Ok(())
/// # }
/// ```
impl From<Counter> for Convert {
    fn from(counter: Counter) -> Self {
        let most = counter.histogram().max_count();
        let threads = counter.output_threads.max(1);
        Self {
            source: Box::new(Counted { counter, most }),
            format: Format::Merkat,
            threads,
            memory: crate::total_memory() / 4 * 3,
            directory: std::env::temp_dir(),
            filter: CountFilter::default(),
        }
    }
}
