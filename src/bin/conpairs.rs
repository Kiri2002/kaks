use std::ffi::OsString;
use std::path::PathBuf;
use std::process::ExitCode;

fn main() -> ExitCode {
    let args: Vec<OsString> = std::env::args_os().skip(1).collect();

    if args.len() != 2 {
        println!("Description: Concatenate all pairs of sequences with AXT format to a pair of sequences.");
        println!("Usage: conpairs [AXT Filename] [Output Filename]");
        return ExitCode::from(1);
    }

    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);

    println!("\nPlease wait while reading sequences and concatenating...");

    match kaks::concatenate_pairs::concatenate_file(&input, &output) {
        Ok(()) => {
            println!("Mission accomplished.");
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("Error: {error}");
            ExitCode::FAILURE
        }
    }
}
