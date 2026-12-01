from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from app.FastaProcessor import FastaProccesor
from Proccesor import main

ROOT = Path(__file__).parents[1]
FASTA = ROOT / "resources" / "uniprotkb_proteome_UP000001450_2024_03_15.fasta"
EXPECTED = Path(__file__).parent / "data" / "sample_expected.csv"

PARAMS = {
    "k": 3,
    "sml": 14,
    "minimal_size": 9,
    "umbral": 2,
    "max_dist_pos": 3,
    "min_cycles_joined": 3,
}


def _rows(df):
    return list(
        zip(
            df["TR"].tolist(),
            df["start"].astype(int).tolist(),
            df["end"].astype(int).tolist(),
            df["SequenceId"].tolist(),
            strict=True,
        )
    )


def _sample_records():
    records = list(SeqIO.parse(FASTA, "fasta"))
    longest = sorted(records, key=lambda record: len(record.seq), reverse=True)[:5]
    sample = records[:25]
    seen = {record.id for record in sample}
    for record in longest:
        if record.id not in seen:
            sample.append(record)
    return sample


def test_sample_matches_previous_results():
    processor = FastaProccesor()
    frames = [processor.process_sequence(record, **PARAMS) for record in _sample_records()]
    got = pd.concat(frames, ignore_index=True)
    expected = pd.read_csv(EXPECTED)
    assert _rows(got) == _rows(expected)


def test_sequence_shorter_than_k_returns_empty_frame():
    record = SeqRecord(Seq("AA"), id="short")
    frame = FastaProccesor().process_sequence(record, k=3)
    assert list(frame.columns) == ["TR", "start", "end", "SequenceId", "Duration"]
    assert frame.empty


def test_parallel_matches_sequential(tmp_path):
    fasta = tmp_path / "toy.fasta"
    fasta.write_text(">a\nNNNNNNNNNNNNNN\n>b\nACACACACACACACACAC\n", encoding="utf-8")
    out = tmp_path / "out"
    records = list(SeqIO.parse(fasta, "fasta"))
    processor = FastaProccesor()
    sequential = pd.concat(
        [processor.process_sequence(record, **PARAMS) for record in records],
        ignore_index=True,
    )
    processor.process_sequences_in_parallel(
        input_fasta_path=str(fasta),
        output_folder_path=str(out),
        workers=2,
        **PARAMS,
    )
    written = list(out.glob("*.csv"))
    assert len(written) == 1
    parallel = pd.read_csv(written[0])
    assert _rows(sequential) == _rows(parallel)


def test_cli_rejects_small_k():
    with pytest.raises(ValueError, match="k-mer size"):
        main(
            [
                "--input_fasta_path",
                "sequences.fasta",
                "--output_folder_path",
                "results",
                "--k_mer_size",
                "2",
            ]
        )
