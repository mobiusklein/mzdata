use std::env;
use std::io;

use mzdata::io::MZReader;
use mzdata::io::PreBufferedStream;
use mzdata::prelude::*;

fn main() -> io::Result<()> {
    env_logger::init();
    let inpath = env::args().nth(1).unwrap_or_else(|| {
        eprintln!("Please provide a path to read an MS data file from, or '-'");
        std::process::exit(1)
    });

    let configs = if inpath == "-" {
        let instream: Box<dyn io::Read> = Box::new(io::stdin().lock());
        let reader = MZReader::<PreBufferedStream<Box<dyn io::Read>>>::open_read_generic(instream)?;
        reader.instrument_configurations().clone()
    } else {
        MZReader::open_path(inpath)?.instrument_configurations().clone()
    };
    for (k, config) in configs.iter() {
        println!("Configuration ID: {k}");
        for component in config.components.iter() {
            println!("\t{:?} -> {}\n", component.component_type, component.order);
            for p in component.params() {
                println!("\t{p}");
            }
        }
        for p in config.params() {
            println!("{p}");
        }
    }

    Ok(())
}
