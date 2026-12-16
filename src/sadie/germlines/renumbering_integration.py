"""
Renumbering Integration for Germlines Module
=============================================

Provides HMM generation from local germlines database for use with
sadie.renumbering.aligners.hmmer module.

This replaces G3 API calls with local database queries.
"""

import logging
import os
from functools import lru_cache
from pathlib import Path
from typing import List, Optional, Tuple

import pyhmmer

from sadie.typing import Chain, Source, Species

logger = logging.getLogger(__name__)

TARGET_WIDTH = 128  # IMGT variable-domain match states


def _xdg_cache_hmm_dir() -> Path:
    base = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    d = base / "sadie" / "germlines" / "hmms"
    d.mkdir(parents=True, exist_ok=True)
    return d


class LocalHMMBuilder:
    """
    Build HMM models from local germlines database.

    This class replaces G3 client for HMM generation in renumbering workflows.
    It queries the germlines manager and builds HMM models using pyhmmer.

    Examples
    --------
    >>> builder = LocalHMMBuilder()
    >>> hmm = builder.get_hmm(species="human", chain="H")
    >>> # Use in renumbering
    >>> from sadie.renumbering.aligners.hmmer import HMMER
    >>> aligner = HMMER(species="human", chains="H")
    """

    def __init__(self):
        """Initialize HMM builder with pyhmmer components."""
        self._init_pyhmmer()

        from sadie.germlines import get_germlines_base_dir

        self.hmm_dir = _xdg_cache_hmm_dir()  # write target — never inside src/sadie/
        self._shipped_dir = get_germlines_base_dir() / "hmms"  # read-only packaged fallback

    def _init_pyhmmer(self):
        """Initialize pyhmmer objects (called on init and unpickle)."""
        self.alphabet = pyhmmer.easel.Alphabet.amino()
        self.builder = pyhmmer.plan7.Builder(self.alphabet, architecture="hand")
        self.background = pyhmmer.plan7.Background(self.alphabet)

    def __getstate__(self):
        """Return state for pickling (exclude unpicklable pyhmmer objects)."""
        state = self.__dict__.copy()
        # Remove pyhmmer objects that can't be pickled
        state.pop("alphabet", None)
        state.pop("builder", None)
        state.pop("background", None)
        return state

    def __setstate__(self, state):
        """Restore state from pickle and reinitialize pyhmmer objects."""
        self.__dict__.update(state)
        self._init_pyhmmer()

    @lru_cache(maxsize=None)
    def get_hmm(self, species: Species, chain: Chain, source: Source = "imgt") -> pyhmmer.plan7.HMM:
        """
        Get or build HMM model for species/chain combination.

        Parameters
        ----------
        species : Species
            Species name (e.g., "human", "mouse")
        chain : Chain
            Chain type ("H", "K", or "L")
        source : Source
            Data source (default: "imgt")

        Returns
        -------
        pyhmmer.plan7.HMM
            Compiled HMM model
        """
        # Check XDG cache first (user-built HMMs), then shipped read-only fallback
        for search_dir in [self.hmm_dir, self._shipped_dir]:
            p = search_dir / f"{species}_{chain}.hmm"
            if p.exists():
                with pyhmmer.plan7.HMMFile(p) as hmm_file:
                    return next(hmm_file)

        # Build new HMM and write to XDG cache (never to src/sadie/)
        logger.info(f"Building HMM for {species} {chain}")
        return self._build_hmm(species, chain, source)

    # Species whose OGRDB sequences lack proper IMGT-gap alignment; served by renaming
    # the macaque HMM so that conserved residues land at the correct IMGT columns
    # (C at 23, W at 41, C at 104, W at 118).  Confirmed by the issue reporter:
    # "When cynomolgus sequence is numbered via macaque profiles, it shows C W C W."
    _MACAQUE_PROXY_SPECIES = frozenset({"cynomolgus", "atlantic_salmon", "rainbow_trout", "zebrafish"})

    def _build_hmm(self, species: str, chain: str, source: str) -> pyhmmer.plan7.HMM:
        """
        Build HMM from germlines database.

        Parameters
        ----------
        species : str
            Species name
        chain : str
            Chain type
        source : str
            Data source

        Returns
        -------
        pyhmmer.plan7.HMM
            Compiled HMM model
        """
        # Exotic species without proper IMGT-gap alignment in OGRDB use a macaque proxy.
        if species in self._MACAQUE_PROXY_SPECIES:
            return self._build_macaque_proxy_hmm(species, chain, source)

        # Get V and J sequences from germlines (returned as separate lists)
        v_pairs, j_pairs = self._get_vj_alignment_pairs(species, chain, source)

        if not v_pairs and not j_pairs:
            raise ValueError(f"No sequences found for {species} {chain}")

        # Create Stockholm alignment
        sto_path = self._write_stockholm(v_pairs, j_pairs, species, chain)

        # Build HMM using pyhmmer — writes to XDG cache (self.hmm_dir), never src/sadie/
        hmm_path = self.hmm_dir / f"{species}_{chain}.hmm"

        with pyhmmer.easel.MSAFile(sto_path, digital=True, alphabet=self.alphabet, format="stockholm") as msa_file:
            msa = next(msa_file)
            hmm, _, _ = self.builder.build_msa(msa, self.background)

        # Save HMM to disk
        hmm.command_line = None  # else written as a COM line holding the invoking script path
        with open(hmm_path, "wb") as f:
            hmm.write(f)

        logger.info(f"Built HMM: {hmm_path}")
        return hmm

    def _build_macaque_proxy_hmm(self, species: str, chain: str, source: str) -> pyhmmer.plan7.HMM:
        """
        Build an HMM for an exotic species by renaming the macaque HMM.

        OGRDB sequences for some species (cynomolgus, fish) use a non-IMGT gap scheme,
        so HMMs built from them have conserved residues at wrong column numbers.  The
        macaque HMM is built from properly IMGT-aligned sequences and places C at column
        23, W at 41, C at 104, W at 118.  HMMER's profile alignment naturally maps the
        query's conserved residues to those columns regardless of species distance.
        """
        # Load a fresh copy from disk to avoid mutating the lru_cache'd macaque object.
        macaque_path: Optional[Path] = None
        for search_dir in [self.hmm_dir, self._shipped_dir]:
            p = search_dir / f"macaque_{chain}.hmm"
            if p.exists():
                macaque_path = p
                break

        if macaque_path is None:
            raise ValueError(
                f"Cannot build proxy HMM for {species} {chain}: "
                f"macaque_{chain}.hmm not found in {self.hmm_dir} or {self._shipped_dir}"
            )

        with pyhmmer.plan7.HMMFile(macaque_path) as f:
            hmm = next(f)

        hmm.name = f"{species}_{chain}".encode()
        hmm.command_line = None

        hmm_path = self.hmm_dir / f"{species}_{chain}.hmm"
        with open(hmm_path, "wb") as fh:
            hmm.write(fh)

        logger.info(f"Built macaque-proxy HMM for {species} {chain}: {hmm_path}")
        return hmm

    def _get_vj_alignment_pairs(
        self, species: str, chain: str, source: str, strict: bool = True
    ) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]:
        """
        Get V and J alignment pairs from germlines database as separate lists.

        Parameters
        ----------
        species : str
            Species name
        chain : str
            Chain type
        source : str
            Data source
        strict : bool
            If True, raise error when genes lack gapped sequences (FR-013)

        Returns
        -------
        Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]
            (v_pairs, j_pairs) where each is a list of (gene_name, gapped_aa_sequence)
        """
        from sadie.germlines import get_manager

        manager = get_manager()
        v_pairs: List[Tuple[str, str]] = []
        j_pairs: List[Tuple[str, str]] = []
        missing_gapped: List[str] = []

        for segment in ["V", "J"]:
            target = v_pairs if segment == "V" else j_pairs
            genes = manager.get_genes(species, segment, chain)

            for gene in genes:
                aa_gapped = gene.sequence_aa_gapped
                if not aa_gapped and gene.sequence_gapped:
                    aa_gapped = self._translate_gapped_nt_to_aa(gene.sequence_gapped)

                if not aa_gapped:
                    missing_gapped.append(gene.name)
                    continue

                if segment == "V":
                    # Skip V genes without the conserved Cys at IMGT position 23 (index 22).
                    # Pseudogenes and sequences with non-canonical deletions corrupt the HMM.
                    if len(aa_gapped) > 22 and aa_gapped[22] != "C":
                        logger.debug(
                            f"Skipping {gene.name}: IMGT pos 23 is {aa_gapped[22]!r} (expected C)"
                        )
                        continue

                    # Fix non-standard CDR1 gap placement.  OGRDB sometimes places a leading
                    # gap at CDR1 position 27 instead of the canonical IMGT insertion
                    # positions (31–35), shifting FR2 by one column in the alignment.
                    aa_gapped = self._fix_cdr1_alignment(aa_gapped)

                target.append((gene.name, aa_gapped))

        if strict and missing_gapped:
            logger.warning(
                f"Genes missing gapped sequences for {species} {chain}: "
                f"{missing_gapped[:10]}{'...' if len(missing_gapped) > 10 else ''}"
            )
            if not v_pairs and not j_pairs:
                raise ValueError(
                    f"Cannot build HMM for {species} {chain}: no genes have "
                    f"gapped sequences. Missing genes: {missing_gapped[:5]}. "
                    f"Ensure germline data includes sequence_aa_gapped or "
                    f"sequence_gapped fields."
                )

        return v_pairs, j_pairs

    @staticmethod
    def _fix_cdr1_alignment(aa: str) -> str:
        """
        Re-gap CDR1 to canonical IMGT positions when a leading gap is present.

        OGRDB sometimes emits sequences with a gap at CDR1 position 27 (index 26)
        instead of packing all insertion gaps into the canonical window (positions
        31-35, indices 30-34).  This shifts FR2 by one column so the conserved Trp
        lands at column 42 instead of 41.

        Fix: if position 27 is a gap, extract the CDR1 residues (indices 26-37),
        strip all gaps, and re-gap using the canonical IMGT pattern — first 4
        residues, then all gap columns, then the remaining residues.  This is a
        no-op when position 27 is not a gap.
        """
        if len(aa) < 38 or aa[26] != ".":
            return aa  # nothing to fix

        cdr1_chars = list(aa[26:38])  # 12 columns (positions 27-38)
        residues = [c for c in cdr1_chars if c != "."]
        n_gaps = 12 - len(residues)
        # Canonical IMGT pattern: first 4 residues, then all gaps, then the rest.
        new_cdr1 = residues[:4] + ["."] * n_gaps + residues[4:]
        return aa[:26] + "".join(new_cdr1) + aa[38:]

    def _translate_gapped_nt_to_aa(self, gapped_nt: str) -> Optional[str]:
        """
        Translate IMGT-gapped nucleotide sequence to gapped amino acid.

        IMGT gaps are represented as dots. We preserve gap positions while
        translating the nucleotide codons to amino acids.

        Parameters
        ----------
        gapped_nt : str
            IMGT-gapped nucleotide sequence (dots for gaps)

        Returns
        -------
        str or None
            Gapped amino acid sequence, or None if translation fails
        """
        from Bio.Seq import Seq

        # Remove gaps to get pure nucleotide sequence
        nt_ungapped = gapped_nt.replace(".", "").replace("-", "")

        # Must be multiple of 3 for translation
        # Truncate to nearest codon boundary
        codon_len = (len(nt_ungapped) // 3) * 3
        if codon_len < 3:
            return None

        nt_for_translation = nt_ungapped[:codon_len]

        try:
            aa_seq = str(Seq(nt_for_translation).translate())
        except Exception:
            return None

        # Now we need to insert gaps at the correct positions
        # IMGT numbering: every 3 nucleotide positions = 1 AA position
        # Gaps in NT sequence need to be mapped to AA positions

        # Build the gapped AA sequence
        aa_gapped_chars = []
        nt_pos = 0
        aa_pos = 0

        i = 0
        while i < len(gapped_nt) and aa_pos < len(aa_seq):
            char = gapped_nt[i]
            if char in (".", "-"):
                # This is a gap - accumulate gaps until we have 3
                gap_count = 0
                while i < len(gapped_nt) and gapped_nt[i] in (".", "-"):
                    gap_count += 1
                    i += 1
                # For every 3 NT gaps, insert 1 AA gap
                aa_gaps = gap_count // 3
                aa_gapped_chars.extend(["."] * aa_gaps)
            else:
                # This is a nucleotide - consume 3 NTs, output 1 AA
                codon_chars = 0
                while i < len(gapped_nt) and codon_chars < 3:
                    if gapped_nt[i] not in (".", "-"):
                        codon_chars += 1
                    i += 1
                if aa_pos < len(aa_seq):
                    aa_gapped_chars.append(aa_seq[aa_pos])
                    aa_pos += 1

        return "".join(aa_gapped_chars) if aa_gapped_chars else None

    def _write_stockholm(
        self,
        v_pairs: List[Tuple[str, str]],
        j_pairs: List[Tuple[str, str]],
        species: str,
        chain: str,
    ) -> Path:
        """
        Write Stockholm alignment file with 128 IMGT match-state columns.

        V genes are right-padded to TARGET_WIDTH; J genes are left-padded so
        their residues sit in the FR4 region of the alignment.  The #=GC RF
        line marks all TARGET_WIDTH columns as match states, which together with
        Builder(architecture="hand") forces pyhmmer to build a 128-state HMM.

        Parameters
        ----------
        v_pairs : List[Tuple[str, str]]
            (name, gapped_aa_sequence) for V genes
        j_pairs : List[Tuple[str, str]]
            (name, gapped_aa_sequence) for J genes
        species : str
            Species name
        chain : str
            Chain type

        Returns
        -------
        Path
            Path to Stockholm file
        """
        sto_dir = self.hmm_dir.parent / "stockholms"
        sto_dir.mkdir(parents=True, exist_ok=True)

        sto_path = sto_dir / f"{species}_{chain}.sto"

        # Build the full set of padded sequences:
        #   V genes → right-padded to TARGET_WIDTH (adds CDR3+FR4 gap columns)
        #   J genes → left-padded to TARGET_WIDTH  (places residues in FR4 region)
        all_pairs: List[Tuple[str, str]] = [
            (name, seq[:TARGET_WIDTH].ljust(TARGET_WIDTH, ".")) for name, seq in v_pairs
        ] + [(name, seq.rjust(TARGET_WIDTH, ".")) for name, seq in j_pairs]

        if not all_pairs:
            raise ValueError(f"No sequences to write for {species} {chain}")

        max_name_len = max(len(name) for name, _ in all_pairs)

        lines = ["# STOCKHOLM 1.0", f"#=GF ID {species}_{chain}", ""]
        for name, seq in all_pairs:
            lines.append(f"{name.ljust(max_name_len)}  {seq}")

        # RF line: all TARGET_WIDTH columns are match states.
        # With Builder(architecture="hand") this forces pyhmmer to produce M=128.
        rf_label = "#=GC RF".ljust(max_name_len + 2)
        lines.append(f"{rf_label}  {'x' * TARGET_WIDTH}")
        lines.append("//")

        sto_path.write_text("\n".join(lines))

        return sto_path


def use_local_hmm_builder() -> bool:
    """
    Check if renumbering should use local HMM builder.

    Returns True if germlines module should be used (default),
    False if G3 API should be used (legacy).

    Returns
    -------
    bool
        True to use local HMM builder, False to use G3
    """
    from sadie.germlines.utils import use_germlines_module

    return use_germlines_module()
