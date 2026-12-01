import concurrent.futures
import os
import re
import time
from datetime import datetime
from functools import partial

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from app.DeBruijnGraph import DeBruijnGraph
from app.GraphProccesor import GraphProccesor


def _process_record(
    record: SeqRecord,
    k: int = 3,
    sml: int = 9,
    minimal_size: int = 9,
    umbral: int = 2,
    max_dist_pos: int = 3,
    min_cycles_joined: int = 3,
):
    start = time.perf_counter()
    bruijn = DeBruijnGraph(sequence=str(record.seq), k=k)
    proccesor = GraphProccesor(
        deBruijinGraph=bruijn,
        sml=sml,
        minimal_size=minimal_size,
        umbral=umbral,
        max_dist_pos=max_dist_pos,
        min_cycles_joined=min_cycles_joined,
    )
    repeats = proccesor.proccess()
    repeats["SequenceId"] = record.id
    repeats["Duration"] = time.perf_counter() - start
    print(repeats.shape[0], record.id)
    return repeats


class FastaProccesor:
    def __get_outputfile_name(self, local_file_fasta, output_folder_path):
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        stem = os.path.splitext(os.path.basename(local_file_fasta))[0] or "results"
        if not re.search(r"\w", stem):
            stem = "results"
        return os.path.join(output_folder_path, f"{stem}_{timestamp}.csv")

    def process_sequence(
        self,
        record: SeqRecord,
        k: int = 3,
        sml: int = 9,
        minimal_size: int = 9,
        umbral: int = 2,
        max_dist_pos: int = 3,
        min_cycles_joined: int = 3,
    ):
        return _process_record(
            record, k, sml, minimal_size, umbral, max_dist_pos, min_cycles_joined
        )

    def __validate_files(self, input_fasta_path, output_folder_path):
        if not input_fasta_path:
            print("Please provide a fasta file path")
            return False
        if not output_folder_path:
            print("Please provide a path to store results")
            return False
        if not os.path.isfile(input_fasta_path):
            print("Input FASTA file does not exist.")
            return False
        try:
            os.makedirs(output_folder_path, exist_ok=True)
        except OSError as exc:
            print(exc)
            return False
        return True

    def process_sequences_in_parallel(
        self,
        input_fasta_path,
        output_folder_path,
        k=3,
        sml=9,
        workers=4,
        minimal_size=9,
        umbral=14,
        max_dist_pos: int = 3,
        min_cycles_joined: int = 3,
    ):
        if not self.__validate_files(
            input_fasta_path=input_fasta_path, output_folder_path=output_folder_path
        ):
            return

        records = list(SeqIO.parse(input_fasta_path, "fasta"))
        if not records:
            print("No sequences found in the FASTA file.")
            return

        worker = partial(
            _process_record,
            k=k,
            sml=sml,
            minimal_size=minimal_size,
            umbral=umbral,
            max_dist_pos=max_dist_pos,
            min_cycles_joined=min_cycles_joined,
        )
        chunksize = max(1, min(32, len(records) // (workers * 4) or 1))
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as executor:
            frames = list(executor.map(worker, records, chunksize=chunksize))

        if not frames:
            return

        all_repeats = pd.concat(frames, ignore_index=True)
        file_path = self.__get_outputfile_name(
            local_file_fasta=input_fasta_path, output_folder_path=output_folder_path
        )
        all_repeats.to_csv(file_path, index=False)
        print(f"Results saved to '{file_path}'.")
