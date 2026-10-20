"""
Different predictors use different allele names, so we need to parse them into a common format.
"""
import re
from dataclasses import dataclass

# Accepts HLA-A*02:01, HLA-A02:01, A*02:01, HLA-A*02:01:01, Mamu-A1*001:01, etc.
_ALLELE_RE = re.compile(r'^(?:(?P<species>[A-Za-z]+)-)?(?P<gene>[A-Za-z0-9]+?)\*?(?P<f1>\d{2,3}):(?P<f2>\d{2,3})(?::\d+)*[A-Z]?$')
_COMPACT_HLA_RE = re.compile(r'^(?:HLA-)?(?P<gene>[ABC])\*?(?P<f1>\d{2})(?P<f2>\d{2})$')


@dataclass(frozen=True)
class Allele:
    species: str
    gene: str
    field1: str
    field2: str

    @property
    def is_human(self) -> bool:
        return self.species == 'HLA'

    @property
    def canonical(self) -> str:
        return '{}-{}*{}:{}'.format(self.species, self.gene, self.field1, self.field2)

    def for_mhcflurry(self) -> str:
        return self.canonical

    def netmhcpan_candidates(self) -> list[str]:
        """
        `netMHCpan -listMHC` gives us the proper format for non-human alleles in netMHCpan,
        which has changed between versions of the tool.
        """
        if self.is_human:
            return ['{}-{}{}:{}'.format(self.species, self.gene, self.field1, self.field2)]

        return [
            '{}-{}:{}{}'.format(self.species, self.gene, self.field1, self.field2),
            '{}-{}*{}{}'.format(self.species, self.gene, self.field1, self.field2),
            '{}-{}{}:{}'.format(self.species, self.gene, self.field1, self.field2),
        ]

    def for_netmhcpan(self) -> str:
        return self.netmhcpan_candidates()[0]

    def for_hlathena(self) -> str | None:
        if not self.is_human:
            return None

        return '{}{}{}'.format(self.gene, self.field1, self.field2)


def parse_allele(name: str) -> Allele:
    s = name.strip()
    m = _ALLELE_RE.match(s)
    if m:
        species = m.group('species') or 'HLA'
        return Allele(species=species, gene=m.group('gene'), field1=m.group('f1'), field2=m.group('f2'))

    m = _COMPACT_HLA_RE.match(s)
    if m:
        return Allele(species='HLA', gene=m.group('gene'), field1=m.group('f1'), field2=m.group('f2'))

    raise ValueError('{} is not a recognized MHC allele name. Expected a form like HLA-A*02:01'.format(name))


def parse_alleles(values: list[str] | str) -> list[Allele]:
    if isinstance(values, str):
        values = [values]

    ret = []
    for v in values:
        for token in re.split(r'[,;\s]+', v):
            if token:
                a = parse_allele(token)
                if a not in ret:
                    ret.append(a)

    return ret
