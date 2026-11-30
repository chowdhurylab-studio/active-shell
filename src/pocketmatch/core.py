"""Faithful implementation of PocketMatch v2.0 Step3-PM_serial scoring."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from math import isfinite, sqrt
from pathlib import Path
import struct
from typing import Iterable, Sequence

_INT = struct.Struct("<i")
_HEADER = struct.Struct("<i32s90i")
_ELEMENT = struct.Struct("<dii")
_END = b"END-FILE" + struct.pack("<ii", 2_147_483_647, 2_147_483_647)
_UNIT_END = struct.pack("<i", -2_147_483_648)
_BINS = 90
_CUTOFF = 0.5
_PAIR_SLOTS = 40


class CabbageFormatError(ValueError):
    """A file is not a complete little-endian PocketMatch v2 cabbage stream."""


@dataclass(frozen=True)
class Element:
    """A sorted descriptor distance and the two encoded source residues."""

    distance: float
    residue1: int
    residue2: int


@dataclass(frozen=True)
class Pocket:
    """One PocketMatch descriptor unit from a concatenated cabbage stream."""

    name_bytes: bytes
    bins: tuple[tuple[Element, ...], ...]

    @property
    def name(self) -> str:
        """The legacy 32-byte pocket name, decoded losslessly as ASCII."""
        return self.name_bytes.rstrip(b"\0").decode("ascii", "replace")

    @property
    def element_count(self) -> int:
        return sum(map(len, self.bins))


@dataclass(frozen=True)
class Comparison:
    """A Step3 comparison, including native-compatible SUMA residue pairs."""

    left: Pocket
    right: Pocket
    p_min: float | None
    p_max: float | None
    left_elements: int
    right_elements: int
    matched_elements: int
    suma_pairs: tuple[tuple[int, int], ...]

    @property
    def suma_score(self) -> int:
        return len(self.suma_pairs)


def read_cabbage(path: str | Path) -> tuple[Pocket, ...]:
    """Read a native v2 cabbage file without invoking the C executable.

    PocketMatch v2 generated its descriptors on 32-bit little-endian x86.
    Accordingly this reader accepts only its 4-byte little-endian integer and
    IEEE-754 double layout, validates every declared unit length, and requires
    the exact legacy ``END-FILE`` sentinel.
    """
    source = Path(path)
    try:
        data = source.read_bytes()
    except OSError as exc:
        raise CabbageFormatError(f"cannot read cabbage file {source}: {exc}") from exc
    if not data:
        raise CabbageFormatError(f"{source}: file is empty")
    if not data.endswith(_END):
        raise CabbageFormatError(
            f"{source}: missing or invalid END-FILE/INT_MAX/INT_MAX sentinel"
        )

    payload_end = len(data) - len(_END)
    offset = 0
    pockets: list[Pocket] = []
    while offset < payload_end:
        if payload_end - offset < _HEADER.size:
            raise CabbageFormatError(
                f"{source}: truncated descriptor header at byte {offset}"
            )
        declared_length = _INT.unpack_from(data, offset)[0]
        if declared_length < _HEADER.size:
            raise CabbageFormatError(
                f"{source}: invalid unit length {declared_length} at byte {offset}"
            )
        end = offset + declared_length
        if end > payload_end:
            raise CabbageFormatError(
                f"{source}: unit at byte {offset} extends past the END-FILE sentinel"
            )
        length, name, *counts = _HEADER.unpack_from(data, offset)
        expected = _HEADER.size + sum(counts) * _ELEMENT.size + len(_UNIT_END)
        if length != expected:
            raise CabbageFormatError(
                f"{source}: unit at byte {offset} declares {length} bytes; "
                f"header counts require {expected}"
            )
        if any(count < 0 for count in counts):
            raise CabbageFormatError(
                f"{source}: negative bin count at byte {offset}"
            )
        element_offset = offset + _HEADER.size
        bins: list[tuple[Element, ...]] = []
        for bin_index, count in enumerate(counts):
            elements: list[Element] = []
            previous = float("-inf")
            for _ in range(count):
                distance, residue1, residue2 = _ELEMENT.unpack_from(data, element_offset)
                if not isfinite(distance):
                    raise CabbageFormatError(
                        f"{source}: non-finite distance in unit at byte {offset}, "
                        f"bin {bin_index}"
                    )
                if distance < previous:
                    raise CabbageFormatError(
                        f"{source}: unsorted distances in unit at byte {offset}, "
                        f"bin {bin_index}"
                    )
                previous = distance
                elements.append(Element(distance, residue1, residue2))
                element_offset += _ELEMENT.size
            bins.append(tuple(elements))
        if data[element_offset:end] != _UNIT_END:
            raise CabbageFormatError(
                f"{source}: unit at byte {offset} has an invalid INT_MIN terminator"
            )
        pockets.append(Pocket(name, tuple(bins)))
        offset = end
    if offset != payload_end:
        raise CabbageFormatError(f"{source}: malformed trailing descriptor bytes")
    if not pockets:
        raise CabbageFormatError(f"{source}: contains no descriptor units")
    return tuple(pockets)


class _NativeHash:
    """The collision and tie behavior of Step3-PM_serial.h's twin_int table."""

    def __init__(self, size: int) -> None:
        self.size = size
        self.rows = [[0, 0, 0] + [0, 0] * size for _ in range(size)]

    def insert(self, source: int, target1: int, target2: int) -> None:
        row_index = source % self.size
        for _ in range(self.size):
            row = self.rows[row_index]
            if row[0] in (0, source):
                row[0] = source
                self._insert_target(row, target1)
                self._insert_target(row, target2)
                return
            row_index = (row_index + 1) % self.size
        raise ValueError("SUMA primary hash overflow; residue key 0 is unsupported")

    def _insert_target(self, row: list[int], target: int) -> None:
        slot = target % self.size
        for _ in range(self.size):
            key_index = 3 + 2 * slot
            if row[key_index] in (0, target):
                row[key_index] = target
                row[key_index + 1] += 1
                if row[key_index + 1] > row[2]:
                    row[1] = target
                    row[2] = row[key_index + 1]
                return
            slot = (slot + 1) % self.size
        raise ValueError("SUMA secondary hash overflow; residue key 0 is unsupported")

    def contains_reciprocal(self, source: int, target: int) -> bool:
        row_index = source % self.size
        for _ in range(self.size):
            row = self.rows[row_index]
            if row[0] == source and row[1] == target:
                return True
            row_index = (row_index + 1) % self.size
        return False


def score_pair(left: Pocket, right: Pocket) -> Comparison:
    """Score one pair using v2 Step3's greedy matching and SUMA tie behavior."""
    left_count = left.element_count
    right_count = right.element_count
    hash_size = int((sqrt(8 * max(left_count, right_count) + 1) + 1) / 2) + 1
    left_hash = _NativeHash(hash_size)
    right_hash = _NativeHash(hash_size)
    matched = 0

    for left_bin, right_bin in zip(left.bins, right.bins):
        left_index = right_index = 0
        while left_index < len(left_bin) and right_index < len(right_bin):
            left_element = left_bin[left_index]
            right_element = right_bin[right_index]
            difference = left_element.distance - right_element.distance
            if -_CUTOFF < difference < _CUTOFF:
                left_hash.insert(
                    left_element.residue1, right_element.residue1, right_element.residue2
                )
                left_hash.insert(
                    left_element.residue2, right_element.residue1, right_element.residue2
                )
                right_hash.insert(
                    right_element.residue1, left_element.residue1, left_element.residue2
                )
                right_hash.insert(
                    right_element.residue2, left_element.residue1, left_element.residue2
                )
                matched += 1
                left_index += 1
                right_index += 1
            elif difference < 0:
                left_index += 1
            else:
                right_index += 1

    pairs = tuple(
        (row[0], row[1])
        for row in left_hash.rows
        if row[0] != 0 and right_hash.contains_reciprocal(row[1], row[0])
    )
    if not left_count or not right_count:
        p_min = p_max = None
    else:
        p_min = matched / min(left_count, right_count)
        p_max = matched / max(left_count, right_count)
    return Comparison(
        left, right, p_min, p_max, left_count, right_count, matched, pairs
    )


def score_all(pockets: Sequence[Pocket]) -> tuple[Comparison, ...]:
    """Return all unique descriptor pairs in their original file order."""
    return tuple(score_pair(left, right) for left, right in combinations(pockets, 2))


def format_scores(comparisons: Iterable[Comparison]) -> str:
    """Format records byte-for-byte like Step3's PocketMatch_score.txt."""
    lines = []
    for record in comparisons:
        if record.p_min is None:
            lines.append(
                f"{record.left.name:<32.32} {record.right.name:<32.32} "
                "NULL____ NULL____ ________ ________ ________ ________\n"
            )
        else:
            lines.append(
                f"{record.left.name:<32.32} {record.right.name:<32.32} "
                f"{record.p_min:8.6f} {record.p_max:8.6f} "
                f"{record.left_elements:8d} {record.right_elements:8d} "
                f"{record.matched_elements:8d} {record.suma_score:8d}\n"
            )
    return "".join(lines)


def _residue_text(value: int) -> str:
    chain, residue = divmod(value, 100_000)
    text = f"{chr(chain + ord('@'))}-{residue:04d}"
    if len(text) != 6:
        raise ValueError(
            f"cannot encode residue {value} in the native fixed-width SUMA format"
        )
    return text


def format_pairs(comparisons: Iterable[Comparison]) -> bytes:
    """Format native 704-byte fixed blocks like PocketMatch_pairs.txt."""
    blocks: list[bytes] = []
    filler = b" ?-0000__?-0000 "
    for record in comparisons:
        block = bytearray(record.left.name_bytes + record.right.name_bytes)
        for source, target in record.suma_pairs[:_PAIR_SLOTS]:
            block.extend(
                (" " + _residue_text(source) + "__" + _residue_text(target) + " ").encode(
                    "ascii"
                )
            )
        block.extend(filler * (_PAIR_SLOTS - min(record.suma_score, _PAIR_SLOTS)))
        blocks.append(bytes(block))
    return b"".join(blocks)
