use std::ffi::OsString;
use std::path::PathBuf;
use std::process::ExitCode;

fn main() -> ExitCode {
    let args: Vec<OsString> = std::env::args_os().skip(1).collect();

    if args.len() != 2 {
        println!("Error(s) in parameters...");
        println!("Description: Convert Clustal/Msf/Nexus/Phylip/Pir format sequences to AXT ones.");
        println!("Usage: axtconvertor [Clustal/Msf/Nexus/Phylip/Pir] [AXT]");
        return ExitCode::from(1);
    }

    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);

    println!("Reading sequences...");
    println!("Converting...");

    match kaks::axt_convertor::convert_file(&input, &output) {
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
