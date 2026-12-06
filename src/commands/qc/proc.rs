use std::{
    io::Write,
    path::PathBuf,
    sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    },
};

use crate::{
    cli::QcOptions,
    commands::qc::{
        base_content::PerBaseSequenceContent, base_quality::PerBaseSequenceQuality,
        dup_levels::SequenceDuplicationLevels, gc_content::PerSequenceGcContent,
        modules::QcModuleType, seq_length::SequenceLengthDistribution,
        seq_quality::PerSequenceQuality,
    },
};

use super::report::table;

use anyhow::{bail, Result};
use binseq::ParallelProcessor;
use log::trace;

use crate::commands::match_output;

const SUMMARY_PATH: &str = "summary.md";

/// TODO: adapter content
#[derive(Clone)]
pub struct QcProcessor {
    outdir: PathBuf,
    modules: Vec<QcModuleType>,
    input_path: String,
    /// Records this thread has seen, added to `num_records` when it completes.
    local_records: usize,
    num_records: Arc<AtomicUsize>,
    num_segments: usize,
    json: bool,
}
impl QcProcessor {
    /// `span_start` is the first record index processed (non-zero with `--span`).
    pub fn new(
        opts: &QcOptions,
        span_start: usize,
        input_path: String,
        num_segments: usize,
    ) -> Result<Self> {
        let mut modules = Vec::default();
        trace!("Loading QC modules...");
        if !opts.skip_base_qual {
            modules.push(QcModuleType::BaseQuality(PerBaseSequenceQuality::default()));
        }
        if !opts.skip_seq_qual {
            modules.push(QcModuleType::SeqQuality(PerSequenceQuality::default()));
        }
        if !opts.skip_base_content {
            modules.push(QcModuleType::BaseContent(PerBaseSequenceContent::default()));
        }
        if !opts.skip_seq_gc {
            modules.push(QcModuleType::GcContent(PerSequenceGcContent::default()));
        }
        if !opts.skip_seq_length {
            modules.push(QcModuleType::SeqLength(
                SequenceLengthDistribution::default(),
            ));
        }
        if !opts.skip_dup_levels || !opts.skip_overrepresented {
            modules.push(QcModuleType::Duplication(SequenceDuplicationLevels::new(
                opts, span_start,
            )));
        }
        trace!("{} modules loaded", modules.len());

        if modules.is_empty() {
            bail!("Must provide at least one QC module to process")
        }
        Ok(Self {
            outdir: PathBuf::from(&opts.outdir),
            modules,
            input_path,
            local_records: 0,
            num_records: Arc::default(),
            num_segments,
            json: opts.json,
        })
    }

    pub fn finish(&mut self) -> Result<()> {
        if !self.outdir.exists() {
            std::fs::create_dir_all(&self.outdir)?;
        }
        self.modules
            .iter_mut()
            .try_for_each(|m| m.finish(&self.outdir))?;
        self.write_summary()?;
        if self.json {
            self.write_json()?;
        }
        Ok(())
    }

    /// Writes `summary.json`: the overview plus each module's structured stats.
    fn write_json(&self) -> Result<()> {
        let modules: serde_json::Map<_, _> = self
            .modules
            .iter()
            .map(QcModuleType::json)
            .filter(|(_, v)| !v.is_null())
            .map(|(k, v)| (k.to_string(), v))
            .collect();
        let report = serde_json::json!({
            "input": self.input_path,
            "reads": self.num_records.load(Ordering::Relaxed),
            "segments": self.num_segments,
            "modules": modules,
        });
        let handle = match_output(Some(self.outdir.join("summary.json")))?;
        serde_json::to_writer_pretty(handle, &report)?;
        Ok(())
    }

    /// Writes the high-level `summary.md` report: an overview table followed
    /// by each module's headline stats (the full data still lives in each
    /// module's own TSV).
    fn write_summary(&self) -> Result<()> {
        let mut handle = match_output(Some(self.outdir.join(SUMMARY_PATH)))?;

        writeln!(handle, "# BQtools QC Report\n")?;
        write!(
            handle,
            "{}",
            table(
                &["Metric", "Value"],
                &[
                    vec!["Input".into(), self.input_path.clone()],
                    vec![
                        "Reads".into(),
                        self.num_records.load(Ordering::Relaxed).to_string(),
                    ],
                    vec!["Segments".into(), self.num_segments.to_string()],
                ],
            )
        )?;
        writeln!(handle)?;

        for module in &self.modules {
            let section = module.summarize();
            if !section.is_empty() {
                writeln!(handle, "{section}")?;
            }
        }

        Ok(())
    }
}
impl ParallelProcessor for QcProcessor {
    fn process_record<R: binseq::prelude::BinseqRecord>(
        &mut self,
        record: R,
    ) -> binseq::Result<()> {
        self.modules.iter_mut().for_each(|m| m.push(&record));
        self.local_records += 1;
        Ok(())
    }

    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        self.modules.iter_mut().for_each(QcModuleType::sync_final);
        self.num_records
            .fetch_add(std::mem::take(&mut self.local_records), Ordering::Relaxed);
        Ok(())
    }
}
