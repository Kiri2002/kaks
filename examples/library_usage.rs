//! Example of using the `kaks` library directly.
//!
//! Run with:
//!
//! ```sh
//! cargo run --example library_usage -- examples/coding.axt
//! ```

use std::env;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

use kaks::{calculate_pair, format_row, GeneticCode, Method};

fn main() -> Result<(), kaks::Error> {
    let input = env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("examples/coding.axt"));

    let records = kaks::axt::read_axt_file(&input)?;
    let code = GeneticCode::standard();
    let stdout = io::stdout();
    let mut writer = BufWriter::new(stdout.lock());

    write!(writer, "{}", kaks::output::header())?;
    for record in records {
        let (first, second) = kaks::seq::split_combined(&record.sequence)?;
        let estimate = calculate_pair(first, second, Method::Ng, code)?;
        write!(writer, "{}", format_row(&record.name, &estimate))?;
    }
    writer.flush()?;

    Ok(())
}
