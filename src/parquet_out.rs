//! Parquet output for the comparison table.
//!
//! Selected by `compare --format tsv|parquet|both` (default `parquet`), and by
//! `toolkit compare-readinfo -o x.parquet`, which picks Parquet from
//! the extension.
//!
//! Why it exists: the comparison table is written once and re-read many times —
//! by the notebooks and by the `toolkit` follow-up commands. Parquet stores each
//! column separately, so a reader touching a few of the 89 columns never pays
//! for the rest. The cost being avoided is **splitting every row into 89
//! fields**, not decompression, which is cheap.
//!
//! Reading a few columns from Parquet is several times faster than from the
//! gzipped TSV, and writing it is faster too. The cost is size: Parquet+zstd is
//! somewhat larger, because a few long-string columns dominate the table and
//! gzip compresses across the whole row stream where Parquet compresses each
//! column alone.
//!
//! **The schema is derived, never restated.** Column names, order and types come
//! from `columns.rs` (`COMPARE_KEY_COLS`, `COMPARE_SIDE_COLS`, `COMPARE_DIFF_COLS`),
//! the same lists that drive the TSV header, so the two cannot drift. This module
//! adds only the nullability rules and the Arrow type for each `ColType`.
//!
//! Layout is **flat** — 89 top-level columns named exactly as the TSV header —
//! rather than nested `aln_a`/`aln_b`/`diff` structs, because the consumers are
//! pandas/polars/DuckDB, where `read_parquet` should be a drop-in for `read_csv`.

use std::fs::File;
use std::io::Write;
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use arrow_array::builder::{BooleanBuilder, Float64Builder, Int64Builder, ListBuilder, StringBuilder};
use arrow_array::{
    Array, ArrayRef, BooleanArray, Float64Array, Int64Array, ListArray, RecordBatch, StringArray,
    UInt64Array,
};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use parquet::arrow::arrow_reader::{ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder};
use parquet::arrow::{ArrowWriter, ProjectionMask};
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::{WriterProperties, DEFAULT_MAX_ROW_GROUP_ROW_COUNT};

use crate::columns::{ColType, COMPARE_DIFF_COLS, COMPARE_KEY_COLS, COMPARE_SIDE_COLS, SIDES, sided};
use crate::comparison_row::{ComparisonRow, DiffValue};
use crate::io_utils::fmt_float;
use crate::junction::{format_junction_tuple, parse_junction_str};

/// Bumped when the Parquet column set, types or null semantics change. Recorded in
/// the file footer so a reader can detect a schema it does not understand.
const SCHEMA_VERSION: &str = "8";

/// Rows per row group in the written file: parquet-rs's own default
/// (1,048,576), set explicitly through
/// `WriterProperties::set_max_row_group_row_count`. `ArrowWriter` keeps the
/// in-progress row group, encoded and compressed, in memory until it closes, so
/// this sets the writer's peak memory against file size: larger row groups
/// compress better (on 908k HG00099 reads: one row group ≈ 189 MB, 20k-row groups
/// ≈ 205 MB) at the cost of holding more of the table in memory while writing.
const ROW_GROUP_ROWS: usize = DEFAULT_MAX_ROW_GROUP_ROW_COUNT;

/// Rows buffered, uncompressed, in the column builders before they are handed
/// to `ArrowWriter` as one batch. Independent of the row-group size: batches
/// are appended to the in-progress row group, which closes at `ROW_GROUP_ROWS`.
const BATCH_ROWS: usize = 20_000;

// ── Column types ─────────────────────────────────────────────────────────────

impl ColType {
    /// The Parquet type. Counts (`U64`) are written as **signed** Int64, so that
    /// subtracting two columns downstream (pandas/numpy, polars) can go negative
    /// instead of wrapping around as unsigned arithmetic would. Values are
    /// converted with a checked `i64::try_from`; see `to_i64`.
    fn arrow(self) -> DataType {
        match self {
            ColType::Str => DataType::Utf8,
            ColType::U64 => DataType::Int64,
            ColType::I64 => DataType::Int64,
            ColType::F64 => DataType::Float64,
            ColType::Bool => DataType::Boolean,
            // The list's item field is what `ListBuilder` produces by default.
            ColType::I64List => DataType::List(Arc::new(Field::new_list_field(DataType::Int64, true))),
        }
    }
}

/// A count as the Int64 it is written as. Counts never realistically exceed
/// `i64::MAX`; if one did, this is an error rather than a wrapped value.
fn to_i64(x: u64) -> Result<i64> {
    i64::try_from(x).with_context(|| format!("count {x} exceeds the Int64 range of the Parquet column"))
}

/// Every column's `ColType`, in schema order (keys, A's side, B's side, the
/// comparison block).
fn column_types() -> Vec<ColType> {
    let mut types: Vec<ColType> = COMPARE_KEY_COLS.iter().map(|c| c.ty).collect();
    for _ in SIDES {
        types.extend(COMPARE_SIDE_COLS.iter().map(|c| c.ty));
    }
    types.extend(COMPARE_DIFF_COLS.iter().map(|c| c.ty));
    types
}

/// Build the flat 89-column schema, deriving names, order and types from
/// `columns.rs`.
///
/// **Nullability** encodes what a null *means*: "undefined", nothing else.
/// - Per-side columns are nullable: they are transported as strings, so a value
///   can be absent (a readinfo table missing a column) or unparseable. Writing a
///   fabricated `0` there is exactly the corruption this format is meant to avoid.
/// - Float columns are nullable: `NaN` means "undefined" (identity with no
///   alignment, a ratio over a zero denominator) and is stored as a null.
/// - The keys, `strand_match` and the computed integer comparison columns are
///   **not** nullable — they are always derived and always present.
///
/// Note `*` (`target_name`/`strand`) and `()` (empty junction set) are **kept as
/// strings**, not nulled: they are meaningful values, and `*` is the mapping
/// indicator downstream code tests against.
pub(crate) fn build_schema() -> SchemaRef {
    let mut fields = Vec::with_capacity(crate::columns::N_COMPARE_COLS);
    for col in COMPARE_KEY_COLS {
        fields.push(Field::new(col.name, col.ty.arrow(), false));
    }
    for side in SIDES {
        for col in COMPARE_SIDE_COLS {
            fields.push(Field::new(sided(col, side), col.ty.arrow(), true));
        }
    }
    for col in COMPARE_DIFF_COLS {
        // Only the float columns can be undefined; everything else is computed.
        let nullable = col.ty == ColType::F64;
        fields.push(Field::new(col.name, col.ty.arrow(), nullable));
    }
    Arc::new(Schema::new(fields))
}

// ── Builders ─────────────────────────────────────────────────────────────────

/// One column's Arrow builder, tagged so the appenders stay type-checked.
enum ColBuilder {
    Str(StringBuilder),
    /// A `U64` count, written as Int64 (see `ColType::arrow`).
    U64(Int64Builder),
    I64(Int64Builder),
    F64(Float64Builder),
    Bool(BooleanBuilder),
    I64List(ListBuilder<Int64Builder>),
}

impl ColBuilder {
    fn new(ty: ColType) -> Self {
        match ty {
            ColType::Str => ColBuilder::Str(StringBuilder::new()),
            ColType::U64 => ColBuilder::U64(Int64Builder::new()),
            ColType::I64 => ColBuilder::I64(Int64Builder::new()),
            ColType::F64 => ColBuilder::F64(Float64Builder::new()),
            ColType::Bool => ColBuilder::Bool(BooleanBuilder::new()),
            ColType::I64List => ColBuilder::I64List(ListBuilder::new(Int64Builder::new())),
        }
    }

    /// Append a per-side transport value, which arrives as a `&str`.
    ///
    /// An empty string becomes a null for every type: for `cs` that is the
    /// unmapped case, and for a numeric column it means the value was absent.
    /// An unparseable numeric also becomes a null rather than a fabricated zero.
    /// `NaN` in a float column becomes a null, since it means "undefined".
    /// A count above `i64::MAX` is an error rather than a wrapped value.
    fn append_raw(&mut self, s: &str) -> Result<()> {
        match self {
            ColBuilder::Str(b) => {
                if s.is_empty() {
                    b.append_null()
                } else {
                    b.append_value(s)
                }
            }
            ColBuilder::U64(b) => b.append_option(s.parse::<u64>().ok().map(to_i64).transpose()?),
            ColBuilder::I64(b) => b.append_option(s.parse::<i64>().ok()),
            ColBuilder::F64(b) => {
                b.append_option(s.parse::<f64>().ok().filter(|v| !v.is_nan()))
            }
            ColBuilder::Bool(b) => b.append_option(s.parse::<bool>().ok()),
            // No per-side column is a list today; a tuple string would parse here.
            ColBuilder::I64List(b) => {
                b.values().append_slice(&parse_junction_str(s));
                b.append(true);
            }
        }
        Ok(())
    }

    /// Append an already-typed comparison-block value.
    fn append_diff(&mut self, v: DiffValue<'_>) -> Result<()> {
        match (self, v) {
            (ColBuilder::Bool(b), DiffValue::Bool(x)) => b.append_value(x),
            (ColBuilder::I64(b), DiffValue::I64(x)) => b.append_value(x),
            (ColBuilder::U64(b), DiffValue::U64(x)) => b.append_value(to_i64(x)?),
            // NaN means "undefined" — store it as a null, not a float NaN.
            (ColBuilder::F64(b), DiffValue::F64(x)) => {
                b.append_option(if x.is_nan() { None } else { Some(x) })
            }
            (ColBuilder::I64List(b), DiffValue::I64List(xs)) => {
                b.values().append_slice(xs);
                b.append(true);
            }
            (_, v) => anyhow::bail!(
                "comparison column type does not match the value produced for it ({v:?}) \
                 — COMPARE_DIFF_COLS and AlignmentDiff::values() disagree"
            ),
        }
        Ok(())
    }

    fn finish(&mut self) -> ArrayRef {
        match self {
            ColBuilder::Str(b) => Arc::new(b.finish()),
            ColBuilder::U64(b) => Arc::new(b.finish()),
            ColBuilder::I64(b) => Arc::new(b.finish()),
            ColBuilder::F64(b) => Arc::new(b.finish()),
            ColBuilder::Bool(b) => Arc::new(b.finish()),
            ColBuilder::I64List(b) => Arc::new(b.finish()),
        }
    }
}

// ── The writer ───────────────────────────────────────────────────────────────

/// Streams `ComparisonRow`s into a Parquet file, one row group per
/// `ROW_GROUP_ROWS` rows.
///
/// Rows are appended into per-column builders and handed to `ArrowWriter` every
/// `BATCH_ROWS` rows; at most one row group is held in memory, encoded, at a time.
pub(crate) struct ComparisonParquetWriter<W: Write + Send> {
    writer: ArrowWriter<W>,
    schema: SchemaRef,
    cols: Vec<ColBuilder>,
    buffered: usize,
    rows_written: u64,
}

impl<W: Write + Send> ComparisonParquetWriter<W> {
    pub(crate) fn new(sink: W) -> Result<Self> {
        Self::with_row_group_rows(sink, ROW_GROUP_ROWS)
    }

    /// `new` with a given row-group size (tests use a small one).
    fn with_row_group_rows(sink: W, row_group_rows: usize) -> Result<Self> {
        let schema = build_schema();
        let props = WriterProperties::builder()
            .set_compression(Compression::ZSTD(
                ZstdLevel::try_new(3).context("invalid zstd level")?,
            ))
            .set_max_row_group_row_count(Some(row_group_rows))
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "maligno_comparison_schema_version".to_string(),
                SCHEMA_VERSION.to_string(),
            )]))
            .build();
        let writer = ArrowWriter::try_new(sink, schema.clone(), Some(props))
            .context("creating the Parquet writer")?;
        let cols = Self::fresh_builders();
        Ok(Self { writer, schema, cols, buffered: 0, rows_written: 0 })
    }

    /// One builder per column, in schema order, from the column definitions
    /// (not the Arrow types: a `U64` count and an `I64` column are both Int64).
    fn fresh_builders() -> Vec<ColBuilder> {
        column_types().into_iter().map(ColBuilder::new).collect()
    }

    /// Append one row, handing the buffered batch to `ArrowWriter` when full.
    pub(crate) fn append(&mut self, row: &ComparisonRow<'_>) -> Result<()> {
        let n = COMPARE_SIDE_COLS.len();
        self.cols[0].append_raw(row.read_name)?;
        match &mut self.cols[1] {
            ColBuilder::U64(b) => b.append_value(to_i64(row.read_len)?),
            _ => unreachable!("query_len is a U64 count"),
        }
        self.cols[2].append_raw(row.label_a)?;
        self.cols[3].append_raw(row.label_b)?;
        for (i, v) in row.aln_a.raw().iter().enumerate() {
            self.cols[4 + i].append_raw(v)?;
        }
        for (i, v) in row.aln_b.raw().iter().enumerate() {
            self.cols[4 + n + i].append_raw(v)?;
        }
        for (i, v) in row.diff.values().into_iter().enumerate() {
            self.cols[4 + 2 * n + i].append_diff(v)?;
        }
        self.buffered += 1;
        self.rows_written += 1;
        if self.buffered >= BATCH_ROWS {
            self.flush_batch()?;
        }
        Ok(())
    }

    /// Hand the buffered rows to `ArrowWriter`, which appends them to the
    /// in-progress row group (closing it at the row-group size), and reset the
    /// builders.
    fn flush_batch(&mut self) -> Result<()> {
        if self.buffered == 0 {
            return Ok(());
        }
        let arrays: Vec<ArrayRef> = self.cols.iter_mut().map(|c| c.finish()).collect();
        let batch = RecordBatch::try_new(self.schema.clone(), arrays)
            .context("assembling a Parquet record batch")?;
        self.writer.write(&batch).context("writing a Parquet record batch")?;
        // `finish()` already reset each builder; drop the buffered count to match.
        self.buffered = 0;
        Ok(())
    }

    /// Flush the last batch and close the file. Returns the row count.
    pub(crate) fn finish(mut self) -> Result<u64> {
        self.flush_batch()?;
        self.writer.close().context("closing the Parquet file")?;
        Ok(self.rows_written)
    }
}

/// Which serialization(s) of the comparison table to write.
///
/// Declared as a clap `ValueEnum`, so an unrecognised value is rejected before the
/// run starts, with the accepted values listed:
/// `error: invalid value 'xml' for '--format <FORMAT>' [possible values: tsv,
/// parquet, both]`.
///
/// The `#[default]` variant (`parquet`) is the single source of truth for the
/// CLI default: `compare`'s `--format` uses a bare `default_value_t`, which
/// takes `OutputFormat::default()`. `find-aln-diff`, `toolkit compare-summary`,
/// `toolkit query-junction-compare` and `toolkit genomic-junction-compare` all read Parquet, so a Parquet-only run works
/// standalone with each of them; pass `--format tsv` (or `both`) for the
/// gzipped TSV.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum)]
pub(crate) enum OutputFormat {
    /// Gzipped TSV only.
    Tsv,
    /// Parquet only.
    #[default]
    Parquet,
    /// Both TSV and Parquet.
    Both,
}

impl OutputFormat {
    pub(crate) fn writes_tsv(self) -> bool {
        matches!(self, OutputFormat::Tsv | OutputFormat::Both)
    }
    pub(crate) fn writes_parquet(self) -> bool {
        matches!(self, OutputFormat::Parquet | OutputFormat::Both)
    }
}

/// True when `path` should be written as Parquet.
///
/// Extension-based, matching the repo's existing convention: `open_input` /
/// `open_output` dispatch on `.gz` the same way, and nothing in maligno sniffs
/// magic bytes. `-` (stdout) has no `.parquet` suffix, so it keeps writing TSV.
pub(crate) fn is_parquet_path(path: &str) -> bool {
    path.ends_with(".parquet")
}

/// Render one Arrow cell back to the string a TSV reader would see for the
/// same value: a null becomes `NaN` for a float column (the "undefined"
/// convention from `append_raw`/`append_diff`) and an empty cell otherwise.
/// Used by the round-trip test below and by the Parquet reader
/// (`ParquetRowReader`), so both input formats hand identical strings
/// to the same downstream parsing/comparison code.
pub(crate) fn arrow_cell_to_string(a: &dyn Array, row: usize) -> String {
    if a.is_null(row) {
        return match a.data_type() {
            DataType::Float64 => "NaN".to_string(),
            _ => String::new(),
        };
    }
    match a.data_type() {
        DataType::Utf8 => a.as_any().downcast_ref::<StringArray>().unwrap().value(row).to_string(),
        // Files written before counts became Int64 store them as UInt64.
        DataType::UInt64 => a.as_any().downcast_ref::<UInt64Array>().unwrap().value(row).to_string(),
        DataType::Int64 => a.as_any().downcast_ref::<Int64Array>().unwrap().value(row).to_string(),
        DataType::Float64 => fmt_float(a.as_any().downcast_ref::<Float64Array>().unwrap().value(row)),
        DataType::Boolean => a.as_any().downcast_ref::<BooleanArray>().unwrap().value(row).to_string(),
        // A junction list, rendered as the TSV's Python tuple text.
        DataType::List(_) => {
            let item = a.as_any().downcast_ref::<ListArray>().unwrap().value(row);
            let ints = item.as_any().downcast_ref::<Int64Array>().expect("a list<int64> column");
            format_junction_tuple(&ints.values()[..])
        }
        other => panic!("unexpected type {other:?}"),
    }
}

/// Row-by-row Parquet reader for the comparison table's **input** side.
/// Cells come out already stringified via `arrow_cell_to_string`, so a
/// consumer written against tab-split TSV rows (column-name → index lookup,
/// then string comparisons/parses) works unchanged against either format.
///
/// Requires a seekable file, so `-` (stdin) is not supported — callers must
/// reject that combination before opening.
pub(crate) struct ParquetRowReader {
    reader: ParquetRecordBatchReader,
    columns: Vec<String>,
    current: Option<RecordBatch>,
    row_in_batch: usize,
}

impl ParquetRowReader {
    /// `columns`: `None` reads every column, in the file's schema order.
    /// `Some(names)` projects to just those columns — the reader never
    /// decodes the rest, which is where Parquet's per-column storage
    /// actually pays off (see the benchmark in this module's doc comment) —
    /// and bails with a clear error if any requested name isn't in the
    /// file's schema. Row order always matches the file's schema order
    /// restricted to the requested set, not the order `columns` was given
    /// in (this is `ProjectionMask`'s documented behavior).
    pub(crate) fn open(path: &str, columns: Option<&[&str]>) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("cannot open '{path}'"))?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)
            .with_context(|| format!("'{path}' is not a valid Parquet file"))?;
        let all_columns: Vec<String> =
            builder.schema().fields().iter().map(|f| f.name().clone()).collect();

        let (columns, builder) = match columns {
            None => (all_columns, builder),
            Some(wanted) => {
                let missing: Vec<&str> = wanted
                    .iter()
                    .copied()
                    .filter(|w| !all_columns.iter().any(|c| c == w))
                    .collect();
                if !missing.is_empty() {
                    bail!(
                        "'{path}' is missing column(s) needed for this command: {}",
                        missing.join(", ")
                    );
                }
                let projected: Vec<String> =
                    all_columns.into_iter().filter(|c| wanted.contains(&c.as_str())).collect();
                let mask = ProjectionMask::columns(builder.parquet_schema(), wanted.iter().copied());
                (projected, builder.with_projection(mask))
            }
        };

        let reader = builder
            .build()
            .with_context(|| format!("reading Parquet file '{path}'"))?;
        Ok(Self { reader, columns, current: None, row_in_batch: 0 })
    }

    pub(crate) fn columns(&self) -> &[String] {
        &self.columns
    }

    /// The next data row as owned string cells, in column order. `None` at EOF.
    pub(crate) fn next_row(&mut self) -> Result<Option<Vec<String>>> {
        loop {
            if let Some(batch) = &self.current {
                if self.row_in_batch < batch.num_rows() {
                    let row: Vec<String> = (0..batch.num_columns())
                        .map(|c| arrow_cell_to_string(batch.column(c).as_ref(), self.row_in_batch))
                        .collect();
                    self.row_in_batch += 1;
                    return Ok(Some(row));
                }
            }
            match self.reader.next() {
                Some(batch) => {
                    self.current = Some(batch.context("reading a Parquet row group")?);
                    self.row_in_batch = 0;
                }
                None => return Ok(None),
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Tests
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io_utils::escape_tsv_field;

    fn lookup(pairs: &[(&str, &'static str)], col: &str) -> &'static str {
        pairs.iter().find(|(k, _)| *k == col).map(|(_, v)| *v).unwrap_or("")
    }

    /// Write rows to a temp Parquet file, read it back as one batch, and also
    /// render the same rows to TSV — so the two can be compared cell by cell.
    fn write_and_read(
        rows: &[(&[(&str, &'static str)], &[(&str, &'static str)])],
    ) -> (RecordBatch, Vec<Vec<String>>) {
        let path = std::env::temp_dir().join(format!(
            "maligno_pq_test_{}_{:?}.parquet",
            std::process::id(),
            std::thread::current().id()
        ));
        let mut tsv_rows = Vec::new();
        {
            let mut w = ComparisonParquetWriter::new(std::fs::File::create(&path).unwrap())
                .expect("writer");
            for (a, b) in rows {
                let row = ComparisonRow::build(
                    "read1",
                    100,
                    "SetA",
                    "SetB",
                    |c| lookup(a, c),
                    |c| lookup(b, c),
                );
                let mut buf: Vec<u8> = Vec::new();
                row.write_tsv_row(&mut buf).unwrap();
                let line = String::from_utf8(buf).unwrap();
                tsv_rows.push(
                    line.trim_end_matches('\n').split('\t').map(String::from).collect(),
                );
                w.append(&row).expect("append");
            }
            assert_eq!(w.finish().unwrap(), rows.len() as u64);
        }
        let file = std::fs::File::open(&path).unwrap();
        let mut reader = ParquetRecordBatchReaderBuilder::try_new(file)
            .unwrap()
            .build()
            .unwrap();
        let batch = reader.next().expect("one batch").unwrap();
        let _ = std::fs::remove_file(&path);
        (batch, tsv_rows)
    }

    /// The documented inverse: render a Parquet cell back to its TSV form.
    fn cell_to_tsv(batch: &RecordBatch, col: usize, row: usize) -> String {
        arrow_cell_to_string(batch.column(col).as_ref(), row)
    }

    #[test]
    fn row_groups_close_at_the_row_group_size() {
        let path = std::env::temp_dir().join(format!(
            "maligno_pq_rowgroups_{}_{:?}.parquet",
            std::process::id(),
            std::thread::current().id()
        ));
        // Row groups of 15,000 rows, filled by 20,000-row batches: groups close
        // at the row-group size, not at batch boundaries.
        let rg_rows = 15_000;
        let n_rows = 2 * rg_rows + 123;
        {
            let mut w =
                ComparisonParquetWriter::with_row_group_rows(std::fs::File::create(&path).unwrap(), rg_rows)
                    .expect("writer");
            let side = [("target_name", "chr1"), ("strand", "+")];
            for _ in 0..n_rows {
                let row = ComparisonRow::build(
                    "read1",
                    100,
                    "SetA",
                    "SetB",
                    |c| lookup(&side, c),
                    |c| lookup(&side, c),
                );
                w.append(&row).expect("append");
            }
            assert_eq!(w.finish().unwrap(), n_rows as u64);
        }
        let file = std::fs::File::open(&path).unwrap();
        let meta = ParquetRecordBatchReaderBuilder::try_new(file).unwrap().metadata().clone();
        let _ = std::fs::remove_file(&path);
        let sizes: Vec<i64> = meta.row_groups().iter().map(|g| g.num_rows()).collect();
        let rg = rg_rows as i64;
        assert_eq!(sizes, vec![rg, rg, 123]);
    }

    // ── the schema is derived, not restated ──────────────────────────────────

    #[test]
    fn schema_field_names_match_the_tsv_header_exactly() {
        let mut buf: Vec<u8> = Vec::new();
        crate::comparison_row::write_compare_header(&mut buf).unwrap();
        let header = String::from_utf8(buf).unwrap();
        let tsv: Vec<&str> = header.trim_end_matches('\n').split('\t').collect();
        let schema = build_schema();
        let arrow: Vec<&str> = schema.fields().iter().map(|f| f.name().as_str()).collect();
        assert_eq!(arrow.len(), crate::columns::N_COMPARE_COLS);
        assert_eq!(arrow, tsv, "Arrow schema and TSV header have drifted apart");
    }

    #[test]
    fn diff_values_agree_with_the_declared_comparison_types() {
        let (batch, _) = write_and_read(&[(&[], &[])]);
        let base = COMPARE_KEY_COLS.len() + 2 * COMPARE_SIDE_COLS.len();
        for (i, col) in COMPARE_DIFF_COLS.iter().enumerate() {
            let got = batch.column(base + i).data_type();
            assert_eq!(got, &col.ty.arrow(), "column {:?} type mismatch", col.name);
        }
    }

    // ── the round trip ───────────────────────────────────────────────────────

    #[test]
    fn parquet_round_trips_to_the_tsv_row() {
        // A mapped/mapped pair and an unmapped/mapped pair, so nulls, "*", "()" and
        // real zeros all appear.
        let mapped_a = [
            ("target_name", "chr1"), ("strand", "+"), ("cs", ":100"),
            ("query_start", "0"), ("query_end", "100"),
            ("target_start", "500"), ("target_end", "600"),
            ("aln_identity", "0.99"), ("query_aln_cov", "1.0"),
            ("as_score", "90"), ("ms_score", "100"), ("query_junctions", "(10, 20)"),
            ("n_insertion_bases", "2"),
        ];
        let mapped_b = [
            ("target_name", "chr1"), ("strand", "+"), ("cs", ":50*at:49"),
            ("query_start", "0"), ("query_end", "100"),
            ("target_start", "500"), ("target_end", "600"),
            ("aln_identity", "0.98"), ("query_aln_cov", "1.0"),
            ("as_score", "88"), ("ms_score", "99"), ("query_junctions", "(10, 30)"),
            ("n_insertion_bases", "4"),
        ];
        let unmapped = [
            ("target_name", "*"), ("strand", "*"), ("cs", ""),
            ("query_start", "0"), ("query_end", "0"),
            ("target_start", "0"), ("target_end", "0"),
            ("aln_identity", "NaN"), ("query_aln_cov", "0.0"),
            ("as_score", "0"), ("ms_score", "0"), ("query_junctions", "()"),
        ];
        let (batch, tsv) = write_and_read(&[
            (&mapped_a, &mapped_b),
            (&unmapped, &mapped_b),
            (&unmapped, &unmapped),
        ]);
        let schema = build_schema();
        let n_side = COMPARE_SIDE_COLS.len();
        // Which columns are escaped on the way into the TSV: both per-side blocks.
        // Not the keys, the labels, or the comparison block.
        let n_cols = 4 + 2 * n_side + COMPARE_DIFF_COLS.len();
        let escaped = |c: usize| (4..4 + 2 * n_side).contains(&c);

        for (r, tsv_row) in tsv.iter().enumerate() {
            assert_eq!(tsv_row.len(), crate::columns::N_COMPARE_COLS);
            for c in 0..n_cols {
                let recovered = cell_to_tsv(&batch, c, r);
                let expect = if escaped(c) { escape_tsv_field(&recovered) } else { recovered };
                assert_eq!(
                    expect, tsv_row[c],
                    "row {r}, column {:?} does not round-trip", schema.field(c).name()
                );
            }
        }
    }

    // ── the null rule ────────────────────────────────────────────────────────

    #[test]
    fn nulls_mean_undefined_and_nothing_else() {
        let unmapped = [
            ("target_name", "*"), ("strand", "*"), ("cs", ""),
            ("aln_identity", "NaN"), ("query_aln_cov", "0.0"),
            ("query_junctions", "()"), ("as_score", "0"),
        ];
        let (batch, _) = write_and_read(&[(&unmapped, &unmapped)]);
        let idx = |name: &str| {
            build_schema().fields().iter().position(|f| f.name() == name).unwrap()
        };
        let is_null = |name: &str| batch.column(idx(name)).is_null(0);

        // Undefined -> null.
        assert!(is_null("cs_A"), "an unmapped cs is undefined, so null");
        assert!(is_null("aln_identity_A"), "NaN identity is undefined, so null");
        assert!(is_null("as_score_ratio"), "a zero denominator is undefined, so null");
        assert!(is_null("aln_identity_diff"), "a diff against NaN is undefined, so null");

        // Meaningful values -> preserved, NOT nulled.
        assert!(!is_null("target_name_A"));
        assert_eq!(
            batch.column(idx("target_name_A")).as_any().downcast_ref::<StringArray>().unwrap().value(0),
            "*", "'*' is the mapping indicator and must survive"
        );
        assert!(!is_null("query_junctions_only_A"));
        let only_a = batch.column(idx("query_junctions_only_A")).as_any().downcast_ref::<ListArray>().unwrap();
        assert_eq!(only_a.value(0).len(), 0, "an empty junction set is an empty list, not a null");
        assert!(!is_null("query_aln_cov_A"), "0.0 coverage is a real zero");
        assert_eq!(
            batch.column(idx("query_aln_cov_A")).as_any().downcast_ref::<Float64Array>().unwrap().value(0),
            0.0
        );
        assert!(!is_null("as_score_A"), "a zero score is a real zero, not a null");
    }

    #[test]
    fn a_missing_numeric_column_becomes_null_not_a_fabricated_zero() {
        // Both accessors return "" for an absent column. Writing 0 there would
        // invent data; null says "we do not know".
        let (batch, _) = write_and_read(&[(&[], &[])]);
        let idx = |name: &str| {
            build_schema().fields().iter().position(|f| f.name() == name).unwrap()
        };
        for c in ["target_start_A", "mapq_A", "n_match_events_B", "as_score_A"] {
            assert!(batch.column(idx(c)).is_null(0), "{c} should be null, not 0");
        }
    }

    // ── the escaping asymmetry (no dataset exercises this) ───────────────────

    #[test]
    fn parquet_stores_the_unescaped_value_while_the_tsv_escapes_it_again() {
        // Per-side values arrive already escaped once (readinfo escaped them on the
        // way out) and the TSV writer escapes again. Parquet stores what it was
        // handed, so the TSV cell is one further escaping of the Parquet cell.
        let a = [("cs", "a\\b"), ("target_name", "chr1")];
        let (batch, tsv) = write_and_read(&[(&a, &[])]);
        let idx = build_schema().fields().iter().position(|f| f.name() == "cs_A").unwrap();
        let pq = batch.column(idx).as_any().downcast_ref::<StringArray>().unwrap().value(0);
        assert_eq!(pq, "a\\b", "Parquet holds the value as received");
        assert_eq!(tsv[0][idx], "a\\\\b", "the TSV holds it escaped once more");
        assert_eq!(escape_tsv_field(pq), tsv[0][idx], "tsv == escape(parquet)");
    }

    // ── metadata ─────────────────────────────────────────────────────────────

    #[test]
    fn footer_carries_the_schema_version() {
        let path = std::env::temp_dir()
            .join(format!("maligno_pq_meta_{}.parquet", std::process::id()));
        {
            let w = ComparisonParquetWriter::new(std::fs::File::create(&path).unwrap()).unwrap();
            w.finish().unwrap();
        }
        let file = std::fs::File::open(&path).unwrap();
        let b = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        let kv = b.metadata().file_metadata().key_value_metadata().cloned().unwrap_or_default();
        let found = kv.iter().find(|k| k.key == "maligno_comparison_schema_version");
        assert_eq!(found.and_then(|k| k.value.clone()).as_deref(), Some(SCHEMA_VERSION));
        let _ = std::fs::remove_file(&path);
    }

    // ── integer types ────────────────────────────────────────────────────────

    #[test]
    fn count_columns_are_written_as_signed_int64() {
        let a: &[(&str, &'static str)] =
            &[("target_name", "chr1"), ("n_softclip_bases_start", "2"), ("n_insertion_bases", "7")];
        let b: &[(&str, &'static str)] =
            &[("target_name", "chr1"), ("n_softclip_bases_start", "39"), ("n_insertion_bases", "0")];
        let (batch, tsv) = write_and_read(&[(a, b)]);
        let schema = batch.schema();
        for name in ["query_len", "n_softclip_bases_start_A", "n_insertion_bases_B", "n_query_junctions_shared"] {
            assert_eq!(schema.field_with_name(name).unwrap().data_type(), &DataType::Int64, "{name}");
        }
        assert!(
            schema.fields().iter().all(|f| f.data_type() != &DataType::UInt64),
            "no column is written as UInt64"
        );
        // B − A on the columns goes negative instead of wrapping.
        let col = |name: &str| {
            let i = schema.index_of(name).unwrap();
            batch.column(i).as_any().downcast_ref::<Int64Array>().unwrap().value(0)
        };
        assert_eq!(col("n_softclip_bases_start_A") - col("n_softclip_bases_start_B"), -37);
        // The cells still render exactly as the TSV holds them.
        let i = schema.index_of("n_softclip_bases_start_B").unwrap();
        assert_eq!(cell_to_tsv(&batch, i, 0), tsv[0][i]);
    }

    #[test]
    fn a_count_beyond_int64_is_an_error_not_a_wrapped_value() {
        assert_eq!(to_i64(42).unwrap(), 42);
        assert_eq!(to_i64(i64::MAX as u64).unwrap(), i64::MAX);
        assert!(to_i64(i64::MAX as u64 + 1).is_err());
        let mut b = ColBuilder::new(ColType::U64);
        assert!(b.append_raw("18446744073709551615").is_err());
        assert!(b.append_raw("12").is_ok());
    }

    #[test]
    fn older_files_with_uint64_columns_still_read() {
        let old = UInt64Array::from(vec![7u64]);
        assert_eq!(arrow_cell_to_string(&old, 0), "7");
    }

    #[test]
    fn output_format_selects_the_right_writers() {
        assert!(OutputFormat::Tsv.writes_tsv());
        assert!(!OutputFormat::Tsv.writes_parquet());
        assert!(!OutputFormat::Parquet.writes_tsv());
        assert!(OutputFormat::Parquet.writes_parquet());
        assert!(OutputFormat::Both.writes_tsv());
        assert!(OutputFormat::Both.writes_parquet());
        // `parquet` is the default; `compare --format` takes it from here.
        assert_eq!(OutputFormat::default(), OutputFormat::Parquet);
    }

    #[test]
    fn extension_selects_the_format() {
        assert!(is_parquet_path("x.parquet"));
        assert!(is_parquet_path("/a/b/AvsB.compare.parquet"));
        assert!(!is_parquet_path("x.tsv.gz"));
        assert!(!is_parquet_path("x.tsv"));
        assert!(!is_parquet_path("-"), "stdout keeps writing TSV");
        assert!(!is_parquet_path("x.parquet.gz"), "Parquet compresses internally");
    }

    // ── ParquetRowReader ─────────────────────────────────────────────────────

    /// Write one row to a temp Parquet file (reusing the writer above) and
    /// return its path. Caller is responsible for removing the file.
    fn write_temp_parquet(tag: &str) -> String {
        let path = std::env::temp_dir()
            .join(format!("maligno_pq_row_reader_{tag}_{}.parquet", std::process::id()));
        let a = [("target_name", "chr1"), ("strand", "+"), ("cs", ":100"),
            ("query_start", "0"), ("query_end", "100"),
            ("target_start", "500"), ("target_end", "600")];
        let b = [("target_name", "chr1"), ("strand", "+"), ("cs", ":50*at:49"),
            ("query_start", "0"), ("query_end", "100"),
            ("target_start", "500"), ("target_end", "600")];
        let mut w = ComparisonParquetWriter::new(std::fs::File::create(&path).unwrap())
            .expect("writer");
        let row = ComparisonRow::build("read1", 100, "SetA", "SetB", |c| lookup(&a, c), |c| lookup(&b, c));
        w.append(&row).expect("append");
        assert_eq!(w.finish().unwrap(), 1);
        path.to_string_lossy().into_owned()
    }

    #[test]
    fn unprojected_reader_yields_every_column_in_schema_order() {
        let path = write_temp_parquet("full");
        let mut r = ParquetRowReader::open(&path, None).unwrap();
        assert_eq!(r.columns().len(), crate::columns::N_COMPARE_COLS, "no projection: every column present");
        assert_eq!(r.columns(), build_schema().fields().iter().map(|f| f.name().clone()).collect::<Vec<_>>().as_slice());
        let row = r.next_row().unwrap().expect("one row");
        assert_eq!(row.len(), crate::columns::N_COMPARE_COLS);
        assert!(r.next_row().unwrap().is_none(), "only one row was written");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn projected_reader_yields_only_the_requested_columns_in_schema_order() {
        let path = write_temp_parquet("proj");
        // Deliberately out of schema order and with a duplicate-ish adjacent
        // pair, to confirm the reader restores file/schema order regardless.
        let wanted = ["target_end_B", "target_name_A", "strand_A", "query_name"];
        let mut r = ParquetRowReader::open(&path, Some(&wanted)).unwrap();
        // Schema order (query_name is column 0; per-side block is A-then-B,
        // COMPARE_SIDE_COLS order): query_name, target_name_A, Strand_A, ..., target_end_B.
        assert_eq!(r.columns(), &["query_name", "target_name_A", "strand_A", "target_end_B"]);
        let row = r.next_row().unwrap().expect("one row");
        assert_eq!(row, vec!["read1", "chr1", "+", "600"]);
        assert!(r.next_row().unwrap().is_none());
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn projecting_a_nonexistent_column_is_a_clear_error() {
        let path = write_temp_parquet("missing");
        let wanted = ["target_name_A", "Not_A_Real_Column"];
        let err = match ParquetRowReader::open(&path, Some(&wanted)) {
            Ok(_) => panic!("expected an error for a nonexistent column"),
            Err(e) => e.to_string(),
        };
        assert!(err.contains("Not_A_Real_Column"), "unexpected error: {err}");
        let _ = std::fs::remove_file(&path);
    }
}
