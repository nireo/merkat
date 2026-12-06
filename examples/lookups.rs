//! Times lookups in a database, for `benches/lookups.py`.
//!
//!     lookups DATABASE QUERIES READS THREADS
//!
//! QUERIES has a k-mer on every line, READS is FASTQ. Every line that is
//! printed is something measured and its value; the sums are to be compared.

use std::error::Error;
use std::hint::black_box;
use std::time::Instant;

use merkat::Database;

fn nanoseconds(started: Instant, lookups: usize) -> f64 {
    started.elapsed().as_secs_f64() * 1e9 / lookups as f64
}

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let [database, queries, reads, threads] = &arguments[..] else {
        return Err("usage: lookups DATABASE QUERIES READS THREADS".into());
    };
    let queries = std::fs::read(queries)?;
    let queries: Vec<&[u8]> = queries.split(|&byte| byte == b'\n').collect();
    let queries: Vec<u64> = queries
        .into_iter()
        .filter(|query| !query.is_empty())
        .map(|query| {
            let code = |base| b"ACGT".iter().position(|&other| other == base);
            let bases = query.iter().map(|&base| code(base).expect("a base") as u64);
            bases.fold(0, |key, base| key << 2 | base)
        })
        .collect();
    let reads = std::fs::read(reads)?;
    let reads: Vec<&[u8]> = reads
        .split(|&byte| byte == b'\n')
        .skip(1)
        .step_by(4)
        .collect();

    let started = Instant::now();
    let database = Database::open(database)?;
    println!("open_seconds {}", started.elapsed().as_secs_f64());
    // The system maps pages the first time that they are touched.
    black_box(database.get_packed_many(&queries)?);

    let started = Instant::now();
    let mut sum = 0;
    for &query in &queries {
        sum += database.get_packed(query)?;
    }
    println!("single_ns {}", nanoseconds(started, queries.len()));
    println!("sum {sum}");

    let started = Instant::now();
    let counts = database.get_packed_many(&queries)?;
    println!("batch_ns {}", nanoseconds(started, queries.len()));
    assert_eq!(counts.iter().sum::<u64>(), sum);

    let (mut along, mut kmers) = (0, 0);
    let started = Instant::now();
    for &read in &reads {
        let counts = database.counts_along(read)?;
        along += counts.iter().sum::<u64>();
        kmers += counts.len();
    }
    println!("along_ns {}", nanoseconds(started, kmers));
    println!("along_sum {along}");

    let started = Instant::now();
    let many = database.counts_along_many(reads.iter().copied())?;
    println!("along_many_ns {}", nanoseconds(started, kmers));
    assert_eq!(many.counts().iter().sum::<u64>(), along);

    let database = database.with_threads(threads.parse()?);
    black_box(database.get_packed_many(&queries)?);
    let started = Instant::now();
    let counts = database.get_packed_many(&queries)?;
    println!("threads_ns {}", nanoseconds(started, queries.len()));
    assert_eq!(counts.iter().sum::<u64>(), sum);

    let started = Instant::now();
    let many = database.counts_along_many(reads.iter().copied())?;
    println!("along_threads_ns {}", nanoseconds(started, kmers));
    assert_eq!(many.counts().iter().sum::<u64>(), along);
    Ok(())
}
