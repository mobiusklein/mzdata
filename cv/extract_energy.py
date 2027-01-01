import gzip
import io
import itertools
import json
import re
import sys

import fastobo
from fastobo.doc import OboDoc
from fastobo.id import PrefixedIdent
from fastobo.term import (
    DefClause,
    IsAClause,
    NameClause,
    TermFrame,
)

ROOT_TERM = PrefixedIdent("MS", "1000045")
EXTRA_ROOTS = [
    PrefixedIdent("MS", "1000138"),
    PrefixedIdent("MS", "1002680"),
    PrefixedIdent("MS", "1003410"),
]

STEPS_TERM = PrefixedIdent("MS", "1004055")

EXTRA_ROOTS.append(STEPS_TERM)

segment_pattern = re.compile(r"(_[a-zA-Z])")


def collect_components(
    cv: OboDoc, base_term: PrefixedIdent
) -> tuple[set[PrefixedIdent], dict[PrefixedIdent, TermFrame]]:
    term: TermFrame
    id_to_clause = {}
    component_ids = {base_term}
    # Make multiple passes
    for term in itertools.chain(cv, cv):
        id_to_clause[term.id] = term
        for clause in term:
            if isinstance(clause, IsAClause) and clause.term in component_ids:
                component_ids.add(term.id)
    return component_ids, id_to_clause


def format_name(match: re.Match) -> str:
    return match.group(1)[-1].upper()


def find_name(term: TermFrame):
    for clause in term:
        if isinstance(clause, NameClause):
            name = str(clause.name)
            return name
    raise LookupError(f"Term name not found for {term.id!s}")


def make_entry_for(term: TermFrame):
    name = None
    parents = []
    descr = ""
    for clause in term:
        if isinstance(clause, NameClause):
            name = str(clause.name)
        if isinstance(clause, IsAClause):
            parents.append(str(clause.term))
        if isinstance(clause, DefClause):
            descr = re.sub(
                r"(\[|\])",
                lambda m: "\\\\" + m.group(1),
                str(clause.definition).replace('"', "'"),
            )

    vname = name
    if "-" in vname:
        vname = vname.replace("-", "_")
    if ":" in vname:
        vname = vname.replace(":", "_")
    if "/" in vname:
        vname = vname.replace("/", "_")
    if "+" in vname:
        vname = vname.replace("+", "plus")
    if "!" in vname:
        vname = vname.replace("!", "_")

    vname = segment_pattern.sub(format_name, vname.replace(" ", "_"))
    vname = vname[0].upper() + vname[1:]

    if vname[0].isdigit():
        vname = "_" + vname

    return f"""
    #[term(cv=MS, accession={term.id.local}, name="{name}", flags={{{0}}}, parents={{{json.dumps(parents)}}})]
    #[doc = "{name} - {descr}"]
    {vname},"""


def generate_term_enum(terms: list[TermFrame], type_name: str):
    buffer = io.StringIO()
    buffer.write("pub enum $Term {".replace("$", type_name))
    for term in terms:
        buffer.write(make_entry_for(term))
    buffer.write("\n}")
    return buffer.getvalue()


def merge_term_sets(term_sets: list[tuple[set, dict]]) -> tuple[set, dict]:
    base_term_ids, base_id_to_clause = (x.copy() for x in term_sets[0])
    for (term_ids, id_to_clause) in term_sets[1:]:
        base_term_ids.update(term_ids)
        base_id_to_clause.update(id_to_clause)
    return (base_term_ids, base_id_to_clause)


def main():
    with gzip.open("./cv/psi-ms.obo.gz") as fh:
        cv: OboDoc = fastobo.load(fh)
    term_ids, id_to_clause = merge_term_sets([collect_components(cv, root) for root in [ROOT_TERM] + EXTRA_ROOTS])
    # t = find_name(id_to_clause[ROOT_TERM])
    # type_name = t.title().replace(" ", "")
    type_name = "DissociationEnergy"

    term_specs = list(map(id_to_clause.get, sorted(term_ids)))
    text = generate_term_enum(term_specs, type_name).encode('utf8')
    sys.stdout.buffer.write(text)


if __name__ == "__main__":
    main()