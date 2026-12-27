"""Chain-local site selectors and their translation to PypKa's numeric keys."""

import re
from dataclasses import dataclass
from typing import Mapping, Optional, Union

from pypka.constants import TERMINAL_OFFSET


def terminal_key(number: int) -> int:
    """Encode a chain-local residue number after insertion mapping."""
    return number + TERMINAL_OFFSET


def terminal_number(key: int) -> int:
    """Decode a known terminal key. Large side-chain numbers are not keys."""
    return key - TERMINAL_OFFSET


@dataclass(frozen=True)
class SiteID:
    """A site in original PDB numbering, independent of internal offsets.

    A blank PDB chain is the literal space. An empty insertion code means
    no insertion. The side chain, NTR and CTR are distinct sites even on
    a single residue, unlike the legacy numeric representation.
    """

    chain: str
    residue_number: int
    insertion_code: str = ""
    terminal: Optional[str] = None

    def __post_init__(self):
        if not isinstance(self.chain, str):
            raise TypeError("chain must be a string")
        if type(self.residue_number) is not int:
            raise TypeError("residue_number must be an integer")
        if not isinstance(self.insertion_code, str) or not re.fullmatch(
            r"[a-zA-Z0-9]?", self.insertion_code
        ):
            raise ValueError("Expected a single insertion code or an empty string")
        if self.terminal not in (None, "NTR", "CTR"):
            raise ValueError("terminal must be None, 'NTR' or 'CTR'")

    @classmethod
    def from_legacy(cls, chain: str, value: Union[int, str]) -> "SiteID":
        """Parse a selector such as 42, '42N', '42A' or '42AC' (not an offset)."""
        if isinstance(value, cls):
            if value.chain != chain:
                raise ValueError(f"Site chain does not match {chain!r}")
            return value
        selector = str(value)
        terminal = {"N": "NTR", "C": "CTR"}.get(selector[-1:])
        if terminal:
            selector = selector[:-1]
        match = re.fullmatch(r"([+-]?[0-9]+)([a-zA-Z]?)", selector)
        if not match:
            raise ValueError(f"Invalid site selector: {value!r}")
        number, insertion = match.groups()
        return cls(chain, int(number), insertion, terminal)

    def to_legacy(self) -> str:
        """Return a selector without chain, rejecting ambiguous insertion codes."""
        if self.insertion_code.isdigit() or (
            not self.terminal and self.insertion_code in ("N", "C")
        ):
            raise ValueError("Insertion code is ambiguous in legacy site notation")
        suffix = self.terminal[0] if self.terminal else ""
        return f"{self.residue_number}{self.insertion_code}{suffix}"

    @classmethod
    def from_site(cls, site) -> "SiteID":
        """Undo terminal numbering before looking up the chain's insertion map."""
        terminal = site.res_name if site.res_name in ("NTR", "CTR") else None
        number = site.getResNumber()
        original, insertion = site.molecule.icodes.get(number, (number, ""))
        return cls(site.molecule.chain, original, insertion, terminal)

    def to_internal(
        self, icodes: Optional[Mapping[int, tuple[int, str]]] = None
    ) -> int:
        """Return the legacy molecule key using this chain's insertion map."""
        number = self.residue_number
        if self.insertion_code or (icodes and (number, "") in icodes.values()):
            matches = [
                key
                for key, original in (icodes or {}).items()
                if original == (number, self.insertion_code)
            ]
            if len(matches) != 1:
                raise ValueError(f"Expected one insertion mapping for {self}")
            number = matches[0]
        elif icodes and number in icodes:
            raise ValueError(f"Residue number collides with an insertion key: {self}")
        return terminal_key(number) if self.terminal else number
