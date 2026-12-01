import json

import numpy as np


class DeBruijnGraph:
    """
    Class to represent a De Bruijn graph.
    """

    def __init__(self, sequence: str = "", k: int = 9) -> None:
        """
        Initialize the De Bruijn graph with a given sequence and k-mer length.

        Args:
            sequence (str): The input protein sequence.
            k (int): The length of k-mers to consider.
        """
        self.__sequence = sequence
        self.__kmer_size = k
        self.__normalized_nodes = {}
        self.__graph = self.__generate_graph()

    @property
    def graph(self):
        return self.__graph.copy()

    @property
    def kmer_size(self):
        return self.__kmer_size

    @kmer_size.setter
    def kmer_size(self, k: int):
        self.__kmer_size = k
        self.__graph = self.__generate_graph()

    @property
    def sequence(self):
        return self.__sequence

    @sequence.setter
    def sequence(self, seq: str):
        self.__sequence = seq
        self.__graph = self.__generate_graph()

    def __str__(self) -> str:
        return json.dumps(self.__graph.tolist())

    def __generate_graph(self):
        """
        Generate the De Bruijn graph based on the sequence and k-mer length.

        Nodes are (k-1)-mers. Each edge keeps the sequence position so repeats
        can be mapped back to the protein. Node ids are rebuilt from scratch
        whenever the sequence or k changes.

        Returns:
            links: The De Bruijn graph representation, shape (n, 3).
        """
        sequence = self.__sequence
        k = self.__kmer_size
        node_length = k - 1
        n_edges = len(sequence) - node_length
        nodes: dict[str, int] = {}
        self.__normalized_nodes = nodes

        if n_edges <= 0:
            return np.empty((0, 3), dtype=np.int64)

        links = np.empty((n_edges, 3), dtype=np.int64)
        cnt = 0
        for i in range(n_edges):
            pref = sequence[i : i + node_length]
            suf = sequence[i + 1 : i + k]
            pref_id = nodes.get(pref)
            if pref_id is None:
                cnt += 1
                pref_id = cnt
                nodes[pref] = pref_id
            suf_id = nodes.get(suf)
            if suf_id is None:
                cnt += 1
                suf_id = cnt
                nodes[suf] = suf_id
            links[i, 0] = pref_id
            links[i, 1] = suf_id
            links[i, 2] = i
        return links

    def get_sub_sequence(self, x0, x1):
        subsequence = "Error"
        if x1 > x0 and self.__sequence and len(self.sequence) > x1 + 1:
            subsequence = self.__sequence[x0 : x1 + 1]

        return subsequence
