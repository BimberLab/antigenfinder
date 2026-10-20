import logging
import os
import shutil
import subprocess
from abc import ABC, abstractmethod

import pandas as pd

from antigenfinder.epitopes.alleles import Allele

logger = logging.getLogger(__name__)

# Every runner returns at least these columns. Tool-specific columns prefixed with the tool name.
COMMON_COLUMNS = ['peptide', 'allele', 'tool', 'score', 'percentile_rank', 'affinity_nM']


class PredictorUnavailableError(RuntimeError):
    pass


class Predictor(ABC):
    name: str = ''
    default_executable: str = ''
    env_var: str = ''
    supported_lengths: range | None = None

    def __init__(self, executable: str | None = None):
        self._executable_arg = executable

    @property
    def executable(self) -> str | None:
        candidate = self._executable_arg or os.environ.get(self.env_var) or self.default_executable
        if not candidate:
            return None

        if os.path.sep in candidate:
            return candidate if os.access(candidate, os.X_OK) else None

        return shutil.which(candidate)

    def is_available(self) -> bool:
        return self.executable is not None

    def require_executable(self) -> str:
        exe = self.executable
        if exe is None:
            raise PredictorUnavailableError(
                '{} was not found. Pass its path on the command line, set {}, or put {} on PATH.'.format(
                    self.name, self.env_var, self.default_executable))

        return exe

    def filter_peptides(self, peptides: list[str]) -> list[str]:
        if self.supported_lengths is None:
            return list(peptides)

        return [p for p in peptides if len(p) in self.supported_lengths]

    def allele_names(self, allele: Allele) -> list[str]:
        raise NotImplementedError

    def supported_alleles(self) -> set[str] | None:
        return None

    def resolve_alleles(self, alleles: list[Allele]) -> dict[str, str]:
        supported = self.supported_alleles()
        resolved = {}
        for a in alleles:
            names = self.allele_names(a)
            match = None
            if names:
                match = names[0] if supported is None else next((n for n in names if n in supported), None)

            if match is None:
                logger.warning('%s: skipping %s%s', self.name, a.canonical,
                               ' (tried {})'.format(', '.join(names)) if names else '')
                continue

            resolved[match] = a.canonical

        return resolved

    def _run(self, cmd: list[str], cwd: str | None = None, env: dict | None = None) -> subprocess.CompletedProcess:
        full_env = os.environ.copy()
        if env:
            full_env.update(env)

        res = subprocess.run(cmd, cwd=cwd, env=full_env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError('{} failed (exit {}): {}\nstdout:\n{}\nstderr:\n{}'.format(
                self.name, res.returncode, ' '.join(cmd), res.stdout[-4000:], res.stderr[-4000:]))

        return res

    @abstractmethod
    def predict(self, peptides: list[str], alleles: list[Allele], workdir: str) -> pd.DataFrame:
        """Return a DataFrame with COMMON_COLUMNS + tool-specific columns."""

    @staticmethod
    def empty_result() -> pd.DataFrame:
        return pd.DataFrame(columns=COMMON_COLUMNS)
