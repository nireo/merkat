//! K-mers counted in memory, converted as a database of them would be, a table
//! at a time, each let go of once it is read.

use std::collections::HashMap;
use std::io;
use std::sync::Mutex;

use super::words::{self, words_of};
use super::{About, Chunk, Convert, Format, Source};
use crate::sorted::poisoned;
use crate::table::{CompactTable, Mixer};
use crate::table_wide::{CompactTableWide, HighKey, LayoutWide, unmix_lo};
use crate::{Counter, Counts, dispatch_wide};

/// Tables, each taken when it is read.
type Slots<T> = Vec<Mutex<Option<T>>>;

fn slots<T>(tables: Vec<T>) -> Slots<T> {
    tables.into_iter().map(|table| Mutex::new(Some(table))).collect()
}

/// Take the table with that number, which is read only once.
fn take<T>(slots: &Slots<T>, index: usize) -> io::Result<T> {
    let taken = slots[index].lock().map_err(poisoned)?.take();
    taken.ok_or_else(|| io::Error::other("what was counted has been converted already"))
}

/// The tables of a counter.
enum Tables {
    Packed {
        mixer: Mixer,
        remainder_bits: u32,
        tables: Slots<CompactTable>,
    },
    Wide(Box<dyn WideTables>),
    Bytes(Slots<HashMap<Vec<u8>, u64, foldhash::fast::RandomState>>),
}

/// Tables of keys of 33 to 256 bases, of any width.
trait WideTables: Send + Sync {
    fn len(&self) -> usize;

    /// Add the k-mers of k bases of the table with that number to `chunk`.
    fn read(&self, k: usize, index: usize, chunk: &mut Chunk) -> io::Result<()>;
}

struct Wide<H: HighKey> {
    layout: LayoutWide,
    tables: Slots<CompactTableWide<H>>,
}

impl<H: HighKey> WideTables for Wide<H> {
    fn len(&self) -> usize {
        self.tables.len()
    }

    fn read(&self, k: usize, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        debug_assert!(H::holds(k));
        let table = take(&self.tables, index)?;
        let base = (index as u64) << self.layout.l_rem_bits;
        for (remainder, hi, count) in table.iter() {
            hi.push_words(unmix_lo(hi, base | remainder), &mut chunk.keys);
            chunk.counts.push(count);
        }
        Ok(())
    }
}

/// What a counter counted, of which every table is a chunk.
struct Counted {
    about: About,
    tables: Tables,
}

impl Source for Counted {
    fn about(&self) -> About {
        self.about
    }

    fn chunks(&self) -> usize {
        match &self.tables {
            Tables::Packed { tables, .. } => tables.len(),
            Tables::Wide(tables) => tables.len(),
            Tables::Bytes(maps) => maps.len(),
        }
    }

    fn read(&self, index: usize, chunk: &mut Chunk) -> io::Result<()> {
        let k = self.about.k;
        match &self.tables {
            Tables::Packed {
                mixer,
                remainder_bits,
                tables,
            } => {
                let table = take(tables, index)?;
                let base = (index as u64) << remainder_bits;
                for (remainder, count) in table.iter() {
                    chunk.keys.push(mixer.unmix(base | remainder));
                    chunk.counts.push(count);
                }
            }
            Tables::Wide(tables) => tables.read(k, index, chunk)?,
            Tables::Bytes(maps) => {
                let (n, mask) = (words_of(k), words::first_mask(k));
                for (kmer, count) in take(maps, index)? {
                    let at = chunk.keys.len();
                    chunk.keys.resize(at + n, 0);
                    for base in kmer {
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

/// Converts what has been counted, as [`Format::Merkat`]: a database of it
/// would hold the same. Its tables are let go of as they are written, so it
/// is written once; writing it again is an error.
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
        let about = About {
            k: counter.k,
            strand: counter.strand,
            kmers: counter.len() as u64,
            most: counter.histogram().max_count(),
            unique: true,
            ordered: false,
        };
        let threads = counter.output_threads;
        let tables = match counter.counts {
            Counts::Packed(counts) => Tables::Packed {
                mixer: counts.mixer(),
                remainder_bits: counts.layout().remainder_bits,
                tables: slots(counts.into_tables()),
            },
            Counts::Wide(counts) => dispatch_wide!(counts, c => Tables::Wide(Box::new(Wide {
                layout: c.layout(),
                tables: slots(c.into_tables()),
            }))),
            Counts::Bytes(counts) => Tables::Bytes(slots(counts.maps)),
        };
        Self::new(Box::new(Counted { about, tables }), Format::Merkat, threads)
    }
}
