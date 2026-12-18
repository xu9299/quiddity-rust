use std::{env, fs, time::Instant};

#[test]
fn capture() {
    let path = env::var("PL_INPUT").unwrap();
    let run = || quiddity::file_api::recognise_with_evidence_file(&path);
    let metered = env::var_os("PL_METER").is_some();
    let started = Instant::now();
    let (response, work) = if metered {
        haecceity::mass::count_integration_work(run)
    } else {
        (run(), 0)
    };
    let elapsed = started.elapsed().as_nanos();
    let (status, text) = match response {
        Ok(doc) => ("ok", doc),
        Err(msg) => ("err", msg),
    };
    println!("CALL {status} {elapsed} {work}");
    fs::write(env::var("PL_OUTPUT").unwrap(), text).unwrap();
}
