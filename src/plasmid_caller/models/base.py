"""Shared machinery for canonical records: (de)serialization and id helpers.

Every record type in records.py is a frozen dataclass inheriting from `Record`.
Frozen because the architectural rule is that a record, once created, is never
mutated in place -- a new interpretation is a new record, referencing the old
one, not an edit to it.
"""
import dataclasses
import hashlib
import json
import uuid


@dataclasses.dataclass(frozen=True)
class Record:
    """Mixin giving every record type generic JSON (de)serialization.

    All fields across every record type are JSON-plain (str/int/float/bool,
    or dict/list of those) -- none nest another Record -- so one generic
    implementation covers all seven entities without per-type boilerplate.
    """

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> "Record":
        return cls(**data)

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), indent=2, sort_keys=True)

    @classmethod
    def from_json(cls, text: str) -> "Record":
        return cls.from_dict(json.loads(text))


def new_id(prefix: str) -> str:
    """A readable, non-content-addressed id for everything but SequenceRecord."""
    return f"{prefix}_{uuid.uuid4().hex}"


def sequence_hash(seq: str) -> str:
    """sha256 of one sequence's uppercased bases -- order/case/whitespace independent.

    Deliberately duplicated from the equivalent `contig_digest()` in
    web/jobs.py rather than imported from it: the web viewer is untouched
    while it's shelved (see the development plan), so this core package does
    not depend on it. Both must compute the same digest for the same
    sequence; if one changes, change the other.
    """
    return hashlib.sha256(seq.upper().encode()).hexdigest()
