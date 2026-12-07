use std::process::{Child, Command};

use anyhow::Result;
use log::warn;

use crate::cli::FileFormat;

use super::{utils::name_fifo, Channel};

/// `{R1}`, `{R2}`, ... : the exec token of segment `i`.
fn token(i: usize) -> String {
    format!("{{R{}}}", i + 1)
}

/// Validate that the exec template contains the substitution tokens required for
/// the file type, so a missing `{}` / `{R1}` / `{R2}` fails fast rather than
/// leaving a FIFO open with no reader (which hangs indefinitely).
///
/// For files of N > 1 segments, at least one of `{R1}`..`{RN}` is required.
/// Supplying a subset is valid: only those segments' FIFOs are created and written.
pub fn validate_template(template: &str, num_segments: usize) -> Result<()> {
    if num_segments > 1 {
        if required_segments(template, num_segments).is_empty() {
            anyhow::bail!(
                "exec template for a file of {num_segments} segments must contain at least one of {{R1}}..{}",
                token(num_segments - 1)
            );
        }
    } else if !template.contains("{}") {
        anyhow::bail!("exec template must contain {{}} for the FIFO path");
    }
    Ok(())
}

/// The segments whose `{Ri}` token the template references.
pub fn required_segments(template: &str, num_segments: usize) -> Vec<usize> {
    (0..num_segments)
        .filter(|&i| template.contains(&token(i)))
        .collect()
}

/// The template token of `channel`: `{}` for single-end, else `{Ri}`.
fn channel_token(channel: Channel) -> String {
    channel.map_or_else(|| "{}".to_string(), token)
}

/// Spawn consumer subprocesses, returning their handles.
///
/// `batch` selects `-X` (one shell invocation with all FIFO paths substituted in)
/// over `-x` (one invocation per FIFO, or per R1/R2 pair for paired files).
///
/// Must be called after FIFOs are created but before writer threads are spawned,
/// because opening a FIFO for writing blocks until a reader connects.
pub fn spawn_consumers(
    template: &str,
    batch: bool,
    basename: &str,
    channels: &[Channel],
    num_pipes: usize,
    format: FileFormat,
) -> Result<Vec<Child>> {
    // FIFO paths of each channel, indexed by pipe
    let paths: Vec<Vec<String>> = channels
        .iter()
        .map(|&ch| {
            (0..num_pipes)
                .map(|pid| name_fifo(basename, pid, ch, format))
                .collect()
        })
        .collect();
    let sh = |cmd: &str| -> Result<Child> {
        log::debug!("exec: sh -c {cmd:?}");
        Ok(Command::new("sh").arg("-c").arg(cmd).spawn()?)
    };
    if !batch {
        return (0..num_pipes)
            .map(|pid| {
                let cmd = channels
                    .iter()
                    .zip(&paths)
                    .fold(template.to_string(), |cmd, (&ch, p)| {
                        cmd.replace(&channel_token(ch), &p[pid])
                    })
                    .replace("{n}", &pid.to_string());
                sh(&cmd)
            })
            .collect();
    }
    if template.contains("{n}") {
        warn!(
            "{{n}} is not expanded by --exec-batch; did you mean -x/--exec (one command per pipe)?"
        );
    }
    // Adjacent tokens of every channel (`{R1} {R2}`) expand as interleaved groups
    // (r1_0 r2_0 r1_1 r2_1 …) so positional paired-argument tools receive each
    // record's FIFOs together; any remaining token expands to its own
    // space-joined list.
    let adjacent: Vec<_> = channels.iter().map(|&ch| channel_token(ch)).collect();
    let interleaved: Vec<&str> = (0..num_pipes)
        .flat_map(|pid| paths.iter().map(move |p| p[pid].as_str()))
        .collect();
    let mut cmd = if channels.len() > 1 {
        template.replace(&adjacent.join(" "), &interleaved.join(" "))
    } else {
        template.to_string()
    };
    for (tok, p) in adjacent.iter().zip(&paths) {
        cmd = cmd.replace(tok, &p.join(" "));
    }
    Ok(vec![sh(&cmd)?])
}
