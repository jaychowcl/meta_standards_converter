# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Publication adapters with exact paths and explicit atomic boundaries."""
from meta_standards_converter.conversion_logging import measured, progress

import csv
import json
import os
import tempfile
from pathlib import Path
from uuid import uuid4
from .contracts import InputError
from .handlers import safe_name


def reserve(paths, context):
    context.stage = "publication"
    resolved = [Path(p).resolve() for p in paths]
    auxiliary = [Path(p).resolve() for p in context.runtime.get("reserved_paths", ())]
    for path in resolved:
        if path in context.protected_inputs or (path.is_file() and path.stat().st_nlink > 1
                and any(p.is_file() and path.samefile(p) for p in context.protected_inputs)):
            raise InputError("output_collision", f"The output would replace an input file at {path}. Choose a separate output path.",
                             location=str(path))
    if len(set(resolved)) != len(resolved) or any(
        p in context.reserved for p in resolved
    ) or any(
        p.is_relative_to(r) or r.is_relative_to(p)
        for p in resolved for r in auxiliary
    ):
        raise InputError(
            "output_collision", "Multiple inputs would publish the same destination"
        )
    existing = next((p for p in resolved if p.exists()), None)
    if not context.runtime["overwrite"] and existing is not None:
        raise InputError(
            "output_exists", f"Destination already exists: {existing.name}", location=str(existing)
        )
    context.reserved.update(resolved)


def atomic_write(path, writer, overwrite):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name("." + path.name + "." + uuid4().hex + ".tmp")
    try:
        with temporary.open("x", encoding="utf-8", newline="") as stream:
            writer(stream)
            stream.flush()
            os.fsync(stream.fileno())
        if overwrite:
            os.replace(temporary, path)
        else:
            os.link(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


@measured("publication")
def publish_jsons(groups, context, item):
    from meta_standards_converter.miniml import MINiMLCodec

    aggregate = context.output_options.get("aggregate", False)
    packages = [p for g in groups for p in g.packages]
    item.payload = packages
    if not context.destination:
        return
    if context.outfile and len(groups) > 1 and not aggregate:
        raise InputError(
            "output_cardinality",
            "Multiple datasets need outdir or explicit aggregation",
        )
    if aggregate:
        paths = [
            (
                context.outfile or context.outdir / (safe_name(item.id) + ".json"),
                packages,
            )
        ]
    else:
        paths = [
            (
                context.outfile or context.outdir / (safe_name(g.dataset_id) + ".json"),
                g.packages,
            )
            for g in groups
        ]
    from meta_standards_converter.sources.receipts import publish_with_receipt, receipt_path
    reserve([dest for path, _ in paths for dest in (path, receipt_path(path))], context)
    progress(0, len(paths), "artifacts")
    for index, (path, values) in enumerate(paths, 1):
        records = (list(item.dataset_outcomes.values()) if aggregate else
                   [item.dataset_outcomes[groups[index - 1].dataset_id]])
        publish_with_receipt(path, MINiMLCodec().encode_many(values), records,
                             overwrite=context.runtime["overwrite"])
        item.artifacts[path.name] = str(path)
        item.companions.setdefault("receipts", {})[path.name] = str(receipt_path(path))
        progress(index, len(paths), "artifacts")


@measured("publication")
def publish_tables(tables, context, item):
    item.payload = tables
    if not context.destination:
        return
    if context.outfile and len(tables) > 1:
        raise InputError(
            "output_cardinality", "Multiple tables require outdir or aggregation"
        )
    paths = [
        (
            context.outfile or context.outdir / (safe_name(key) + "." + context.target),
            table,
        )
        for key, table in tables.items()
    ]
    reserve([p for p, _ in paths], context)
    progress(0, len(paths), "artifacts")
    for index, (path, table) in enumerate(paths, 1):

        def write(stream):
            writer = csv.DictWriter(
                stream,
                fieldnames=table.columns,
                delimiter="\t" if context.target == "tsv" else ",",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(table.rows)

        atomic_write(path, write, context.runtime["overwrite"])
        item.artifacts[path.name] = str(path)
        progress(index, len(paths), "artifacts")


@measured("publication")
def publish_magetab(tables, context, item):
    from meta_standards_converter.magetab.writer import MAGETabWriter
    from meta_standards_converter.expression.components import _publish_bundle
    from meta_standards_converter.magetab.validation import validate_magetab

    for table in tables:
        validate_magetab(table)

    writer = MAGETabWriter()
    names = [safe_name(writer._magetab_accession(t)) for t in tables]
    item.dataset_ids = tuple(names)
    item.payload = tables
    if not context.destination:
        return
    if context.outfile:
        raise InputError(
            "output_cardinality", "MAGE-TAB requires outdir for its IDF/SDRF pair"
        )
    destinations = [
        (context.outdir / (name + ".idf.txt"), context.outdir / (name + ".sdrf.txt"))
        for name in names
    ]
    reserve([p for pair in destinations for p in pair], context)
    progress(0, 3 * len(destinations), "artifacts")
    for index, (table, (idf, sdrf)) in enumerate(zip(tables, destinations), 1):
        with tempfile.TemporaryDirectory(prefix="msc-magetab-") as temporary:
            writer.write(table, temporary)
            published = _publish_bundle(
                {
                    "idf": Path(temporary) / idf.name,
                    "sdrf": Path(temporary) / sdrf.name,
                },
                {"idf": idf, "sdrf": sdrf},
                overwrite=context.runtime["overwrite"],
            )
        item.artifacts[idf.name] = str(idf)
        item.artifacts[sdrf.name] = str(sdrf)
        item.artifacts[idf.stem + ".bundle_pointer"] = str(published.pointer_path)
        progress(3 * index, 3 * len(destinations), "artifacts")
