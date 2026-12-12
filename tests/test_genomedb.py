"""Tests for the schema, loader, queries and integrity checks."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import pytest

from genomedb import benchmark, load, quality, queries
from genomedb.db import MYSQL, SQLITE, adapt, connect, split_statements

ROOT = Path(__file__).resolve().parents[1]
SQL_DIR = ROOT / "sql"
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"


# --- dialect handling --------------------------------------------------------


def test_placeholders_are_rewritten_for_mysql():
    sql = "SELECT * FROM gene WHERE gene_name = ? AND chrom = ?"
    assert adapt(sql, SQLITE) == sql
    assert adapt(sql, MYSQL) == ("SELECT * FROM gene WHERE gene_name = %s AND chrom = %s")


def test_statement_splitting_ignores_semicolons_in_strings():
    script = "SELECT ';' AS a; SELECT 2;"
    assert split_statements(script) == ["SELECT ';' AS a", "SELECT 2"]


def test_statement_splitting_ignores_semicolons_in_comments():
    script = "-- a comment; with a semicolon\nSELECT 1;\nSELECT 2;"
    statements = split_statements(script)
    assert len(statements) == 2
    assert statements[1] == "SELECT 2"


def test_statement_splitting_keeps_a_trailing_statement_without_semicolon():
    assert split_statements("SELECT 1; SELECT 2") == ["SELECT 1", "SELECT 2"]


# --- a small database built from fixtures ------------------------------------


def _write_tsv(
    path: Path, header: list[str], rows: list[list[str]], gzipped: bool = False
) -> Path:
    text = "\t".join(header) + "\n" + "\n".join("\t".join(r) for r in rows) + "\n"
    if gzipped:
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def tiny_db(tmp_path):
    """A three-gene database, small enough to reason about exactly."""
    data = tmp_path / "data"
    data.mkdir()

    _write_tsv(
        data / "genes.tsv",
        [
            "Gene stable ID",
            "Gene name",
            "Chromosome/scaffold name",
            "Gene start (bp)",
            "Gene end (bp)",
            "Strand",
            "Gene type",
        ],
        [
            ["G1", "AAA", "20", "100", "900", "1", "protein_coding"],
            ["G2", "BBB", "21", "200", "800", "-1", "protein_coding"],
            # Strand 0 is invalid and must be rejected, not silently coerced.
            ["G3", "CCC", "21", "300", "700", "0", "lncRNA"],
        ],
    )
    _write_tsv(
        data / "transcripts_exons.tsv",
        [
            "Gene stable ID",
            "Transcript stable ID",
            "Transcript start (bp)",
            "Transcript end (bp)",
            "Transcript length (including UTRs and CDS)",
            "Exon stable ID",
            "Exon rank in transcript",
            "Exon region start (bp)",
            "Exon region end (bp)",
        ],
        [
            # T1 and T2 both use E1: the shared exon Q7 exists to find.
            ["G1", "T1", "100", "500", "400", "E1", "1", "100", "200"],
            ["G1", "T1", "100", "500", "400", "E2", "2", "400", "500"],
            ["G1", "T2", "100", "900", "800", "E1", "1", "100", "200"],
            ["G1", "T2", "100", "900", "800", "E3", "2", "800", "900"],
            ["G2", "T3", "200", "800", "600", "E4", "1", "200", "800"],
            # Belongs to the rejected gene G3, so must be rejected too.
            ["G3", "T4", "300", "700", "400", "E5", "1", "300", "700"],
        ],
    )
    _write_tsv(
        data / "go.tsv",
        [
            "Gene stable ID",
            "GO term accession",
            "GO term name",
            "GO term definition",
            "GO domain",
        ],
        [
            ["G1", "GO:0001", "alpha", '"some definition" [GOC:x]', "biological_process"],
            ["G1", "GO:0002", "beta", "another", "molecular_function"],
            ["G2", "GO:0001", "alpha", "def", "biological_process"],
            ["G2", "GO:0003", "gamma", "def", "cellular_component"],
            # Missing domain: the class of row the original silently dropped.
            ["G2", "GO:0004", "delta", "def", ""],
            # Missing accession entirely.
            ["G1", "", "", "", "biological_process"],
        ],
    )

    conn = connect(sqlite_path=tmp_path / "test.sqlite")
    report = load.build(conn, data, SQL_DIR)
    yield conn, report
    conn.close()


def test_invalid_strand_is_rejected(tiny_db):
    _, report = tiny_db
    assert report.inserted["gene"] == 2
    assert report.rejected["gene: strand not 1 or -1"] == 1


def test_rows_depending_on_a_rejected_gene_are_also_rejected(tiny_db):
    """A transcript of a rejected gene would otherwise violate the foreign key."""
    _, report = tiny_db
    assert report.rejected["transcript: gene_id not in gene table"] == 1
    assert report.inserted["transcript"] == 3


def test_incomplete_go_rows_are_counted_not_silently_dropped(tiny_db):
    _, report = tiny_db
    assert report.rejected["go: unmapped or missing domain"] == 1
    assert report.rejected["go: no accession"] == 1
    assert report.total_rejected == 4


def test_every_rejection_carries_an_example(tiny_db):
    _, report = tiny_db
    assert set(report.rejected) == set(report.examples)


def test_exons_are_shared_between_transcripts(tiny_db):
    """The many-to-many model is the point; E1 belongs to both T1 and T2."""
    conn, _ = tiny_db
    assert conn.scalar("SELECT COUNT(*) FROM exon") == 4
    assert conn.scalar("SELECT COUNT(*) FROM transcript_exon") == 5
    assert (
        conn.scalar(
            "SELECT COUNT(DISTINCT transcript_id) FROM transcript_exon WHERE exon_id = 'E1'"
        )
        == 2
    )


def test_transcript_length_is_populated(tiny_db):
    """The original schema declared columns the loader never filled."""
    conn, _ = tiny_db
    assert conn.scalar("SELECT COUNT(*) FROM transcript WHERE tx_length IS NULL") == 0


def test_integrity_checks_pass_on_a_clean_load(tiny_db):
    conn, _ = tiny_db
    report = quality.report(conn)
    assert report["all_passed"], report["failed"]


def test_foreign_keys_are_enforced(tiny_db):
    """SQLite disables foreign keys by default; the connection must turn them on."""
    import sqlite3

    conn, _ = tiny_db
    with pytest.raises(sqlite3.IntegrityError):
        conn.execute(
            "INSERT INTO transcript (transcript_id, gene_id, tx_start, tx_end)"
            " VALUES ('T9', 'NO_SUCH_GENE', 1, 2)"
        )


def test_check_constraint_rejects_an_invalid_namespace(tiny_db):
    import sqlite3

    conn, _ = tiny_db
    with pytest.raises(sqlite3.IntegrityError):
        conn.execute(
            "INSERT INTO go_term (go_id, go_name, go_namespace) VALUES ('GO:9', 'x', 'ZZ')"
        )


def test_check_constraint_rejects_an_inverted_span(tiny_db):
    import sqlite3

    conn, _ = tiny_db
    with pytest.raises(sqlite3.IntegrityError):
        conn.execute(
            "INSERT INTO gene (gene_id, gene_name, chrom, gene_start, gene_end,"
            " strand, biotype) VALUES ('G9', 'x', '1', 500, 100, 1, 'protein_coding')"
        )


# --- queries -----------------------------------------------------------------


def test_every_query_has_a_file():
    for query in queries.QUERIES:
        assert (SQL_DIR / "queries" / query.filename).exists(), query.name


def test_parameterised_queries_accept_their_parameter(tiny_db):
    conn, _ = tiny_db
    _, rows = queries.run(conn, queries.BY_NAME["Q1"], SQL_DIR, ("AAA",))
    assert {row[2] for row in rows} == {"T1", "T2"}

    _, none = queries.run(conn, queries.BY_NAME["Q1"], SQL_DIR, ("NOT_A_GENE",))
    assert none == []


def test_q7_finds_the_shared_exon(tiny_db):
    conn, _ = tiny_db
    columns, rows = queries.run(conn, queries.BY_NAME["Q7"], SQL_DIR)
    by_gene = {row[0]: dict(zip(columns, row, strict=True)) for row in rows}
    assert by_gene["G1"]["total_unique_exons"] == 3
    assert by_gene["G1"]["shared_exons"] == 1


def test_all_queries_run_and_write_headers(tiny_db, tmp_path):
    conn, _ = tiny_db
    summary = queries.run_all(conn, SQL_DIR, tmp_path / "out")
    assert set(summary) == {q.name for q in queries.QUERIES}

    for query in queries.QUERIES:
        path = tmp_path / "out" / f"{query.name}.tsv"
        header = path.read_text(encoding="utf-8").splitlines()[0].split("\t")
        assert header and all(header), f"{query.name} wrote an empty header"


def test_written_results_round_trip(tiny_db, tmp_path):
    conn, _ = tiny_db
    columns, rows = queries.run(conn, queries.BY_NAME["Q5"], SQL_DIR)
    path = queries.write_tsv(columns, rows, tmp_path / "Q5.tsv")
    with path.open(encoding="utf-8") as handle:
        read_back = list(csv.DictReader(handle, delimiter="\t"))
    assert len(read_back) == len(rows)
    assert set(read_back[0]) == set(columns)


# --- benchmark ---------------------------------------------------------------


def test_indexes_can_be_dropped_and_recreated(tiny_db):
    conn, _ = tiny_db
    names = benchmark.drop_indexes(conn, SQL_DIR)
    assert names, "indexes.sql declared no indexes"
    assert all(name.startswith("idx_") for name in names)
    benchmark.create_indexes(conn, SQL_DIR)


def test_benchmark_reports_a_speedup_for_every_query(tiny_db):
    conn, _ = tiny_db
    comparisons = benchmark.compare(conn, SQL_DIR, repeats=1)
    assert len(comparisons) == len(queries.QUERIES)
    assert all(c.speedup > 0 for c in comparisons)

    summary = benchmark.summarise(comparisons)
    assert summary["queries"] == len(queries.QUERIES)


def test_automatic_primary_key_indexes_do_not_count_as_index_use():
    """SQLite names its implicit indexes sqlite_autoindex_*; only idx_* is ours."""
    timing = benchmark.Timing(
        "Q", "t", 0.01, 1, "SEARCH g USING INDEX sqlite_autoindex_gene_1"
    )
    indexed = benchmark.Timing("Q", "t", 0.01, 1, "SEARCH g USING INDEX idx_gene_name")
    assert not benchmark.Comparison(timing, timing).uses_an_index
    assert benchmark.Comparison(timing, indexed).uses_an_index


# --- the shipped database ----------------------------------------------------


@pytest.mark.skipif(
    not (RESULTS_DIR / "quality_report.json").exists(), reason="run `make build` first"
)
def test_shipped_quality_report_passed():
    import json

    report = json.loads((RESULTS_DIR / "quality_report.json").read_text())
    assert report["all_passed"], report["failed"]
    assert report["counts"]["gene"] > 700


@pytest.mark.skipif(not (RESULTS_DIR / "Q5.tsv").exists(), reason="run `make queries` first")
def test_all_three_go_namespaces_are_present():
    """The original result file contained only BP; all three should be loaded."""
    with (RESULTS_DIR / "Q5.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["go_namespace"] for row in rows} == {"BP", "MF", "CC"}


# --- CLI argument handling ---------------------------------------------------


def test_shared_options_are_accepted_after_the_subcommand():
    """`genomedb build --results-dir out` must parse.

    Declaring the shared options only on the top-level parser makes that an
    error and forces `genomedb --results-dir out build`, which is not the order
    anyone reaches for. A CI run caught exactly that.
    """
    from genomedb.cli import build_parser

    parser = build_parser()
    for command in ("build", "query", "check", "benchmark", "gene X", "go GO:1"):
        argv = [*command.split(), "--results-dir", "out", "--sql-dir", "sql"]
        args = parser.parse_args(argv)
        assert str(args.results_dir) == "out"
        assert str(args.sql_dir) == "sql"


def test_every_subcommand_binds_a_handler():
    from genomedb.cli import build_parser

    parser = build_parser()
    for command in ("build", "query", "check", "benchmark", "gene X", "go GO:1"):
        args = parser.parse_args(command.split())
        assert callable(args.func), command


# --- interval structures -----------------------------------------------------


def test_bin_assignment_contains_the_interval():
    """An interval's own bin must be among the bins a query for it searches."""
    from genomedb import intervals

    for start, end in [
        (0, 1000),
        (100_000, 200_000),
        (1_000_000, 1_000_100),
        (0, 200_000_000),
    ]:
        assigned = intervals.assign_bin(start, end)
        assert assigned in intervals.overlapping_bins(start, end)


def test_larger_intervals_land_in_coarser_bins():
    """The scheme's whole point: a feature too big for a fine bin moves up."""
    from genomedb import intervals

    small = intervals.assign_bin(1_000_000, 1_000_100)
    huge = intervals.assign_bin(0, 200_000_000)
    assert huge < small  # coarser levels have lower bin numbers


def test_a_query_touches_few_bins():
    from genomedb import intervals

    assert len(intervals.overlapping_bins(1_000_000, 2_000_000)) < 20


@pytest.fixture
def interval_db(tiny_db):
    from genomedb import intervals

    conn, _ = tiny_db
    for strategy in intervals.STRATEGIES:
        intervals.build(conn, strategy.name)
    return conn


def test_all_strategies_return_identical_results(interval_db):
    """A faster structure that returns different rows is not a faster structure."""
    from genomedb import intervals

    windows = [("20", 0, 1000), ("20", 150, 450), ("21", 0, 1000), ("20", 5000, 6000)]
    for chrom, start, end in windows:
        results = {}
        for strategy in intervals.STRATEGIES:
            rows = intervals.query(interval_db, strategy.name, chrom, start, end)
            results[strategy.name] = tuple(row[0] for row in rows)
        assert len(set(results.values())) == 1, (chrom, start, end, results)


def test_rtree_is_exact_above_float32_precision(interval_db):
    """Coordinates above 2^24 must not be rounded into a false overlap.

    A float32 R*Tree stores 40,010,999 as 40,010,996, so a window ending three
    bases before the gene would report it. Every strategy must agree on windows
    that stop one base short of either end, and none may return the gene.
    """
    from genomedb import intervals

    start, end = 40_010_999, 40_020_001
    interval_db.execute(
        "INSERT INTO gene (gene_id, gene_name, chrom, gene_start, gene_end, strand, biotype)"
        " VALUES ('G9', 'FAR', '20', ?, ?, 1, 'protein_coding')",
        (start, end),
    )
    interval_db.commit()
    for strategy in intervals.STRATEGIES:
        intervals.build(interval_db, strategy.name)

    for chrom, lo, hi in [("20", start - 1000, start - 1), ("20", end + 1, end + 1000)]:
        for strategy in intervals.STRATEGIES:
            rows = intervals.query(interval_db, strategy.name, chrom, lo, hi)
            assert rows == [], (strategy.name, lo, hi, rows)

    for strategy in intervals.STRATEGIES:
        rows = intervals.query(interval_db, strategy.name, "20", start - 1000, start)
        assert rows == [("G9", "FAR", start, end)], (strategy.name, rows)


# --- scaling -----------------------------------------------------------------


def test_a_flat_response_is_not_classified_as_a_growth_law():
    """Fitting a law to noise is the failure mode this guards against."""
    from genomedb import scaling

    sizes = [1_000, 4_000, 16_000, 64_000, 256_000]
    flat = [7.0, 7.3, 7.2, 7.5, 8.0]
    assert scaling.classify(sizes, flat)["verdict"] == "O(1)"


def test_linear_growth_is_recognised():
    from genomedb import scaling

    sizes = [1_000, 4_000, 16_000, 64_000, 256_000]
    linear = [float(s) for s in sizes]
    result = scaling.classify(sizes, linear)
    assert result["verdict"] == "O(n)"
    assert result["linear"]["r_squared"] > 0.99


def test_logarithmic_growth_is_recognised():
    import math

    from genomedb import scaling

    sizes = [1_000, 4_000, 16_000, 64_000, 256_000]
    logarithmic = [math.log2(s) for s in sizes]
    result = scaling.classify(sizes, logarithmic)
    assert result["verdict"] == "O(log n)"


def test_synthetic_intervals_are_valid_and_reproducible():
    from genomedb import scaling

    first = scaling.synthesise(500)
    assert first == scaling.synthesise(500)
    assert len(first) == 500
    for _identifier, _chrom, start, end in first:
        assert end > start
        assert 0 <= start < scaling.COORDINATE_SPAN


# --- coordinate conventions and external validation --------------------------


def test_bed_conversion_is_lossless():
    """1-based inclusive to 0-based half-open and back."""
    from genomedb import external

    for chrom, start, end in [("20", 87250, 97094), ("21", 1, 1), ("X", 500, 1500)]:
        assert external.from_bed(*external.to_bed(chrom, start, end)) == (chrom, start, end)


def test_bed_conversion_moves_only_the_start():
    """A 1-based inclusive [87250, 97094] is BED [87249, 97094)."""
    from genomedb import external

    assert external.to_bed("20", 87250, 97094) == ("20", 87249, 97094)


def test_overlap_is_inclusive_not_half_open(interval_db):
    """Ensembl coordinates are 1-based inclusive.

    A gene ending exactly where a window begins shares one base with it and
    does overlap. Treating the coordinates as half-open silently drops those,
    which is the classic genomics off-by-one.
    """
    from genomedb import intervals

    # G1 spans 100-900 inclusive on chromosome 20.
    assert intervals.query(interval_db, "btree", "20", 900, 1000) != []
    assert intervals.query(interval_db, "btree", "20", 901, 1000) == []
    assert intervals.query(interval_db, "btree", "20", 50, 100) != []
    assert intervals.query(interval_db, "btree", "20", 50, 99) == []


def test_all_strategies_share_the_inclusive_convention(interval_db):
    """An off-by-one in the shared predicate would pass the agreement test."""
    from genomedb import intervals

    for strategy in intervals.STRATEGIES:
        touching = intervals.query(interval_db, strategy.name, "20", 900, 1000)
        assert [r[0] for r in touching] == ["G1"], strategy.name


def test_region_stats_lengths_are_inclusive(interval_db):
    """The same off-by-one, one layer up: a span of [100, 900] is 801 bases.

    The overlap predicate had tests for this convention and the reported lengths
    did not, so every length in results/intervals.json was one base short.
    """
    from genomedb import intervals

    # G1 spans 100-900 and G2 spans 200-800. G3 is rejected for its invalid strand.
    assert intervals.region_stats(interval_db) == {
        "genes": 2,
        "shortest_bp": 601,
        "longest_bp": 801,
        "mean_bp": 701.0,
    }


# --- normalisation -----------------------------------------------------------


def test_every_relation_is_in_bcnf():
    from genomedb import normalisation

    result = normalisation.check()
    assert result["all_in_bcnf"], result["violating_relations"]


def test_a_non_superkey_determinant_is_caught():
    """The check must be capable of failing, or it proves nothing."""
    from genomedb.normalisation import Dependency, Relation

    # chrom -> biotype is not implied by any key: a violation by construction.
    broken = Relation(
        name="broken",
        attributes=("gene_id", "chrom", "biotype"),
        candidate_keys=(("gene_id",),),
        dependencies=(Dependency("broken", ("chrom",), ("biotype",)),),
    )
    assert not broken.in_bcnf
    assert len(broken.violations()) == 1


def test_trivial_dependencies_do_not_violate_bcnf():
    from genomedb.normalisation import Dependency, Relation

    trivial = Relation(
        name="t",
        attributes=("a", "b"),
        candidate_keys=(("a",),),
        dependencies=(Dependency("t", ("a", "b"), ("b",)),),
    )
    assert trivial.in_bcnf


def test_exon_rank_depends_on_the_whole_composite_key():
    """The same exon can be ranked differently in different transcripts, so
    rank is a property of the pairing, not of the exon."""
    from genomedb import normalisation

    junction = next(r for r in normalisation.SCHEMA if r.name == "transcript_exon")
    assert junction.candidate_keys == (("transcript_id", "exon_id"),)
    assert junction.in_bcnf


def test_declared_dependencies_hold_in_the_data(tiny_db):
    from genomedb import normalisation

    conn, _ = tiny_db
    result = normalisation.verify_against_data(conn)
    assert result["checked"] == 5
    assert result["violations"] == {}
    assert result["all_hold"]


def test_dependency_check_finds_a_multi_column_violation(tiny_db, monkeypatch):
    """The check must be able to fail, including on a multi-column dependent."""
    from genomedb import normalisation
    from genomedb.normalisation import Dependency, Relation

    conn, _ = tiny_db
    conn.execute("CREATE TABLE fd_probe (k INTEGER, v TEXT, w TEXT)")
    conn.executemany(
        "INSERT INTO fd_probe (k, v, w) VALUES (?, ?, ?)",
        [(1, "a", "x"), (1, "a", "y"), (2, "c", "z"), (2, "c", "z")],
    )
    conn.commit()
    probe = Relation(
        name="fd_probe",
        attributes=("k", "v", "w"),
        candidate_keys=(("k", "v", "w"),),
        dependencies=(Dependency("fd_probe", ("k",), ("v", "w")),),
    )
    monkeypatch.setattr(normalisation, "SCHEMA", (probe,))

    result = normalisation.verify_against_data(conn)
    assert result["violations"] == {"fd_probe: k -> v, w": 1}
    assert not result["all_hold"]


def test_a_dependency_check_that_cannot_run_does_not_hold(tiny_db, monkeypatch):
    from genomedb import normalisation
    from genomedb.normalisation import Dependency, Relation

    conn, _ = tiny_db
    broken = Relation(
        name="gene",
        attributes=("gene_id", "no_such_column"),
        candidate_keys=(("gene_id",),),
        dependencies=(Dependency("gene", ("gene_id",), ("no_such_column",)),),
    )
    monkeypatch.setattr(normalisation, "SCHEMA", (broken,))

    result = normalisation.verify_against_data(conn)
    assert not result["all_hold"]


def test_denormalisation_measures_a_real_trade_off(tiny_db):
    from genomedb import normalisation

    conn, _ = tiny_db
    result = normalisation.measure_denormalisation(conn, repeats=3)
    assert result["rows"] > 0
    assert result["rows_disagreeing_now"] == 0
    assert result["normalised_ms"] > 0 and result["denormalised_ms"] > 0


@pytest.mark.skipif(
    __import__("shutil").which("bedtools") is None, reason="bedtools not installed"
)
def test_agrees_with_bedtools_on_boundary_windows(interval_db):
    """The check that caught the off-by-one.

    Boundary windows sit exactly on a gene's first and last base, which is
    where a coordinate-convention error has to show. Random windows agreed even
    while the bug was present.
    """
    from genomedb import external

    windows = external.boundary_windows(interval_db, limit=3)
    comparison = external.validate(interval_db, windows)
    assert comparison.agrees, (
        comparison.only_ours,
        comparison.only_bedtools,
    )


@pytest.mark.skipif(
    __import__("shutil").which("bedtools") is None, reason="bedtools not installed"
)
def test_the_bedtools_check_can_actually_fail(interval_db, monkeypatch):
    """A validation never seen to fail is not yet a validation.

    Reverting the inclusive comparison to the half-open one must make bedtools
    disagree; if it does not, the check has no power.
    """
    from genomedb import external, intervals

    monkeypatch.setattr(
        intervals,
        "BTREE_SQL",
        intervals.BTREE_SQL.replace("<= ?", "< ?").replace(">= ?", "> ?"),
    )
    windows = external.boundary_windows(interval_db, limit=3)
    assert not external.validate(interval_db, windows).agrees


def test_no_module_uses_the_half_open_convention_on_coordinates():
    """One convention across the codebase.

    The overlap predicate is inclusive because Ensembl coordinates are 1-based
    inclusive. A module that quietly uses `<` and `>` on the same columns is
    either a bug or a lesson someone will copy.
    """
    import re

    source_dir = Path(__file__).resolve().parents[1] / "src" / "genomedb"
    pattern = re.compile(r"(span_start|gene_start|min_start)\s*<\s*\?")

    offenders = [
        path.name
        for path in source_dir.glob("*.py")
        if pattern.search(path.read_text(encoding="utf-8"))
    ]
    assert not offenders, f"half-open comparison on coordinates in: {offenders}"


# --- binning schemes ---------------------------------------------------------


def test_the_classic_scheme_cannot_hold_a_genome():
    """UCSC's five-level scheme reaches 512 Mb, which is why it is applied per
    chromosome: the longest human chromosome fits, a whole genome never does."""
    from genomedb import intervals

    assert intervals.BIN_RANGE == 536_870_912
    assert intervals.scheme_for(200_000_000) is intervals.BIN_OFFSETS
    assert intervals.scheme_for(3_000_000_000) is intervals.BIN_OFFSETS_EXTENDED


def test_a_coordinate_beyond_every_scheme_is_refused():
    from genomedb import intervals

    with pytest.raises(ValueError, match="exceeds even the extended"):
        intervals.scheme_for(intervals.BIN_RANGE_EXTENDED + 1)


def test_bins_round_trip_under_both_schemes():
    """An interval's own bin must appear in the set a query for it searches."""
    import random

    from genomedb import intervals

    for ceiling in (500_000_000, 3_000_000_000):
        scheme = intervals.scheme_for(ceiling)
        rng = random.Random(1)
        for _ in range(2000):
            start = rng.randrange(0, ceiling)
            end = start + rng.randrange(1, 2_000_000)
            assert intervals.assign_bin(start, end, scheme) in intervals.overlapping_bins(
                start, end, scheme
            )


def test_mixing_schemes_would_lose_the_interval():
    """Why the scheme is fixed per dataset rather than per interval.

    A small interval binned under the classic scheme is not found by a query
    using extended offsets: the two numberings do not correspond.
    """
    from genomedb import intervals

    start, end = 1_000_000, 1_000_100
    classic = intervals.assign_bin(start, end, intervals.BIN_OFFSETS)
    extended_query = intervals.overlapping_bins(start, end, intervals.BIN_OFFSETS_EXTENDED)
    assert classic not in extended_query


# --- hardware-independent measurement ----------------------------------------


def test_vm_step_counts_are_deterministic(tiny_db):
    """Wall time depends on the machine; VM steps do not."""
    conn, _ = tiny_db
    sql = "SELECT gene_id FROM gene WHERE gene_name = ?"
    conn.count_vm_steps(sql, ("AAA",))  # warm the page cache
    counts = {conn.count_vm_steps(sql, ("AAA",)) for _ in range(4)}
    assert len(counts) == 1, f"VM step counts varied: {counts}"
    assert counts.pop() > 0


def test_vm_steps_are_unavailable_rather_than_faked_on_other_backends():
    from genomedb.db import MYSQL, Connection

    class _Fake:
        def cursor(self):  # pragma: no cover - never reached
            raise AssertionError

    assert Connection(_Fake(), MYSQL).count_vm_steps("SELECT 1") == -1


# --- real interval data ------------------------------------------------------


@pytest.mark.skipif(
    not (DATA_DIR / "genes_all.tsv.gz").exists(), reason="whole-genome export missing"
)
def test_real_intervals_are_projected_onto_one_axis():
    """Chromosome coordinates restart at 1, so a position alone is ambiguous."""
    from genomedb import scaling

    rows = scaling.load_real_intervals(DATA_DIR, 5000)
    assert len({chrom for _, chrom, _, _ in rows}) == 1
    assert all(end > start for _, _, start, end in rows)
    assert max(end for *_, end in rows) > 2_000_000_000


@pytest.mark.skipif(
    not (DATA_DIR / "genes_all.tsv.gz").exists(), reason="whole-genome export missing"
)
def test_sizes_beyond_the_real_data_are_reported_not_faked():
    """Asking for more genes than exist must not silently return fewer."""
    from genomedb import scaling

    sizes, available = scaling.usable_sizes([1000, 10_000, 10_000_000], DATA_DIR)
    assert available is not None
    assert 10_000_000 not in sizes
    assert max(sizes) == available


# --- regressions -------------------------------------------------------------

GENE_HEADER = [
    "Gene stable ID",
    "Gene name",
    "Chromosome/scaffold name",
    "Gene start (bp)",
    "Gene end (bp)",
    "Strand",
    "Gene type",
]


def test_bins_take_half_open_coordinates_from_inclusive_ones():
    """Two inclusive intervals sharing one base must share a bin, on any edge."""
    from genomedb import intervals

    edge = 1 << intervals.BIN_FIRST_SHIFT
    for boundary in (edge, 8 * edge, 64 * edge):
        for gene, window in (
            ((boundary - 500, boundary), (boundary, boundary + 500)),
            ((boundary, boundary + 500), (boundary - 500, boundary)),
            ((boundary, boundary), (boundary, boundary)),
        ):
            assigned = intervals.assign_bin(*intervals.half_open(*gene), intervals.BIN_OFFSETS)
            searched = intervals.overlapping_bins(
                *intervals.half_open(*window), intervals.BIN_OFFSETS
            )
            assert assigned in searched, (gene, window)


def test_binning_finds_a_gene_touching_a_window_on_a_bin_edge(interval_db):
    """The off-by-one that no gene on chromosomes 20 and 21 happens to expose.

    A gene ending exactly on a 128 kb bin edge shares one base with a window
    starting there. The B-tree and the R*Tree found it; binning looked one bin
    to the right and did not.
    """
    from genomedb import intervals

    edge = 1 << intervals.BIN_FIRST_SHIFT
    insert = (
        "INSERT INTO gene (gene_id, gene_name, chrom, gene_start, gene_end, strand, biotype)"
        " VALUES (?, ?, '20', ?, ?, 1, 'protein_coding')"
    )
    interval_db.execute(insert, ("GE", "ENDS_ON_EDGE", edge - 72, edge))
    interval_db.execute(insert, ("GS", "STARTS_ON_EDGE", 2 * edge, 2 * edge + 300))
    interval_db.commit()
    for strategy in intervals.STRATEGIES:
        intervals.build(interval_db, strategy.name)

    for window, expected in (
        (("20", edge, edge + 128), "GE"),
        (("20", 2 * edge - 144, 2 * edge), "GS"),
    ):
        for strategy in intervals.STRATEGIES:
            found = [row[0] for row in intervals.query(interval_db, strategy.name, *window)]
            assert expected in found, (strategy.name, window, found)


def test_malformed_gene_rows_are_rejected_not_fatal(tmp_path):
    """A bad row costs one rejection, not the load."""
    path = _write_tsv(
        tmp_path / "genes.tsv",
        GENE_HEADER,
        [
            ["G1", "GOOD", "20", "100", "900", "1", "protein_coding"],
            ["G2", "INVERTED", "20", "900", "100", "1", "protein_coding"],
            ["G3", "NOT_A_NUMBER", "20", "NA", "900", "1", "protein_coding"],
            ["", "NO_ID", "20", "100", "900", "1", "protein_coding"],
        ],
    )
    conn = connect(sqlite_path=tmp_path / "bad.sqlite")
    load.create_schema(conn, SQL_DIR)
    report = load.LoadReport()

    accepted = load.load_genes(conn, path, report)

    assert accepted == {"G1"}
    assert report.rejected["gene: start and end are not a valid span"] == 2
    assert report.rejected["gene: no gene_id"] == 1
    conn.close()


def test_malformed_exon_rows_are_rejected_not_fatal(tmp_path):
    header = [
        "Gene stable ID",
        "Transcript stable ID",
        "Transcript start (bp)",
        "Transcript end (bp)",
        "Transcript length (including UTRs and CDS)",
        "Exon stable ID",
        "Exon rank in transcript",
        "Exon region start (bp)",
        "Exon region end (bp)",
    ]
    genes = _write_tsv(
        tmp_path / "genes.tsv",
        GENE_HEADER,
        [["G1", "GOOD", "20", "100", "900", "1", "protein_coding"]],
    )
    exons = _write_tsv(
        tmp_path / "transcripts_exons.tsv",
        header,
        [
            ["G1", "T1", "100", "900", "800", "E1", "1", "100", "200"],
            ["G1", "T1", "100", "900", "800", "E2", "2", "500", "400"],  # inverted exon
            ["G1", "T1", "100", "900", "800", "E3", "0", "600", "700"],  # ranks start at 1
            ["G1", "T2", "x", "900", "800", "E4", "1", "600", "700"],  # not a number
        ],
    )
    conn = connect(sqlite_path=tmp_path / "bad.sqlite")
    load.create_schema(conn, SQL_DIR)
    report = load.LoadReport()

    load.load_transcripts_and_exons(conn, exons, load.load_genes(conn, genes, report), report)

    assert report.inserted["transcript_exon"] == 1
    assert report.rejected["transcript_exon: span or exon rank not valid"] == 3
    conn.close()


def test_benchmark_summary_records_the_repeats_it_ran(tiny_db):
    conn, _ = tiny_db
    comparisons = benchmark.compare(conn, SQL_DIR, repeats=2)
    assert benchmark.summarise(comparisons, 2)["repeats"] == 2


def test_duplicated_exon_ranks_fail_the_contiguity_check(tiny_db):
    """Ranks 1, 1, 3 have the right maximum and the right count, and are wrong."""
    conn, _ = tiny_db
    conn.execute("INSERT INTO transcript_exon VALUES ('T1', 'E3', 3)")
    conn.execute(
        "UPDATE transcript_exon SET exon_rank = 1 WHERE transcript_id = 'T1' AND exon_id = 'E2'"
    )
    conn.commit()
    assert "non_contiguous_exon_ranks" in quality.report(conn)["failed"]


def test_measuring_leaves_no_scratch_table_behind(tiny_db):
    from genomedb import normalisation

    conn, _ = tiny_db
    normalisation.measure_denormalisation(conn, repeats=1)
    leftover = conn.scalar(
        "SELECT COUNT(*) FROM sqlite_master WHERE name = 'transcript_denorm'"
    )
    assert leftover == 0


def test_a_lookup_reuses_its_structure_and_a_rebuild_drops_it(tiny_db):
    from genomedb import intervals

    conn, _ = tiny_db
    intervals.ensure(conn, "binning")
    conn.execute("DELETE FROM gene_bin")
    conn.commit()

    intervals.ensure(conn, "binning")
    assert conn.scalar("SELECT COUNT(*) FROM gene_bin") == 0, "ensure rebuilt it"

    load.create_schema(conn, SQL_DIR)
    assert conn.scalar("SELECT COUNT(*) FROM sqlite_master WHERE name = 'gene_bin'") == 0


def test_q7_order_is_total(tiny_db):
    """Ties on both counts fall back to gene_id, so the result file is stable."""
    statement = queries.BY_NAME["Q7"].sql(SQL_DIR)
    assert statement.rstrip().rstrip(";").endswith("g.gene_id")
