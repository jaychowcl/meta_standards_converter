# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Explicit legacy source import into canonical MSC MINiML 3.0."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, replace
import re
from typing import Any, Mapping

from .model import MINiMLModelError, MINiMLPackage, MINiMLValidationIssue
from .harmonization import (
    HarmonizedValue,
    iter_harmonized_values,
    named_harmonized_rows,
    next_harmonized_index,
    parse_harmonized_key,
)


@dataclass(frozen=True)
class MINiMLMigrationResult:
    package: MINiMLPackage
    diagnostics: tuple[MINiMLValidationIssue, ...] = ()


class MINiMLV1Migrator:
    """Translate legacy/unversioned source packages directly into the v3 model."""

    def migrate(self, value: Mapping[str, Any]) -> MINiMLMigrationResult:
        if not isinstance(value, Mapping):
            raise MINiMLModelError("legacy MINiML package must be an object")
        version = value.get("miniml_schema_version")
        if version not in (None, "1.0"):
            raise MINiMLModelError(f"cannot migrate MINiML schema version {version!r}; supply MSC MINiML 3.0 or regenerate from source")
        legacy = deepcopy(dict(value))
        diagnostics: list[MINiMLValidationIssue] = []
        mage_tab = legacy.pop("mage_tab", None)
        source_format = "MAGE-TAB" if isinstance(mage_tab, Mapping) else "GEO MINiML"
        source_version = legacy.pop("version", None)
        schema_location = legacy.pop("schema_location", None)
        source_documents = self._documents(mage_tab)
        legacy["miniml_schema_version"] = "3.1"
        legacy["source"] = {
            "format": source_format,
            **({"version": str(source_version)} if source_version is not None else {}),
            **({"schema_location": schema_location} if schema_location is not None else {}),
            **({"documents": source_documents} if source_documents else {}),
        }
        self._migrate_core(legacy)
        if isinstance(mage_tab, Mapping):
            self._fold_model(legacy, mage_tab.get("model"))
            if mage_tab.get("roundtrip") is not None:
                diagnostics.append(
                    MINiMLValidationIssue(
                        "/mage_tab/roundtrip",
                        "source_layout_dropped",
                        "Raw IDF/SDRF source layout is not part of MSC MINiML 3.0.",
                    )
                )
        package = MINiMLPackage.from_mapping(MINiMLPackage.from_mapping(legacy).to_mapping())
        diagnostics.extend(package.validate())
        return MINiMLMigrationResult(package, tuple(diagnostics))

    @staticmethod
    def _documents(mage_tab: Any) -> list[dict[str, str]]:
        if not isinstance(mage_tab, Mapping):
            return []
        names: list[tuple[str, str, dict[str, str] | None]] = []
        source = mage_tab.get("source")
        if isinstance(source, Mapping):
            for item in source.get("documents", []) or []:
                if isinstance(item, Mapping) and item.get("kind") and item.get("name"):
                    record = {
                        key: str(item[key])
                        for key in ("kind", "name", "uri", "sha256", "media_type")
                        if item.get(key)
                    }
                    names.append((record["kind"], record["name"], record))
            if source.get("idf"):
                names.append(("idf", str(source["idf"]), None))
            for name in source.get("sdrf", []) or []:
                if name:
                    names.append(("sdrf", str(name), None))
        model = mage_tab.get("model")
        if isinstance(model, Mapping):
            for item in model.get("sdrfs", []) or []:
                if isinstance(item, Mapping) and item.get("name"):
                    names.append(("sdrf", str(item["name"]), None))
        roundtrip = mage_tab.get("roundtrip")
        if isinstance(roundtrip, Mapping):
            for item in roundtrip.get("sdrfs", []) or []:
                if isinstance(item, Mapping) and item.get("name"):
                    names.append(("sdrf", str(item["name"]), None))
        result = {}
        for kind, name, record in names:
            result.setdefault((kind, name), record or {"kind": kind, "name": name})
        return list(result.values())

    @classmethod
    def _migrate_core(cls, package: dict[str, Any]) -> None:
        for contributor in cls._mappings(package.get("contributor")):
            contributor.pop("position", None)
            roles = contributor.pop("role", contributor.get("roles"))
            if roles is not None:
                contributor["roles"] = [cls._ontology_value(item) for item in cls._items(roles)]
        for sample in cls._mappings(package.get("sample")):
            for ref_name in ("contact_ref",):
                cls._remove_positions(sample.get(ref_name))
            channels = cls._sort_positioned(sample.get("channel"))
            if channels:
                sample["channel"] = channels
            for channel in cls._mappings(sample.get("channel")):
                channel.pop("position", None)
                cls._fold_harmonization(channel)
                if channel.get("source") is not None:
                    channel["source"] = cls._ontology_value(channel["source"])
                if channel.get("molecule") is not None:
                    channel["molecule"] = cls._ontology_value(channel["molecule"])
                channel["characteristics"] = [
                    cls._named_value(item) for item in cls._items(channel.get("characteristics"))
                ]
            cls._normalize_inline_contributors(sample)
        for platform in cls._mappings(package.get("platform")):
            cls._normalize_inline_contributors(platform)
        series = package.get("series")
        if isinstance(series, dict):
            for ref_name in ("sample_ref", "contributor_ref", "contact_ref"):
                ordered = cls._sort_positioned(series.get(ref_name))
                if ordered:
                    series[ref_name] = ordered
                cls._remove_positions(series.get(ref_name))
            cls._normalize_inline_contributors(series)
            if "type" in series:
                series["type"] = [cls._ontology_value(item) for item in cls._items(series["type"])]
            for variable in cls._mappings(series.get("variable")):
                if variable.get("type") is not None:
                    variable["type"] = cls._ontology_value(variable["type"])

    @classmethod
    def _fold_harmonization(cls, channel: dict[str, Any]) -> None:
        """Keep named hz rows and fold private legacy values directly into v3."""
        rows = [cls._named_value(item) for item in cls._items(channel.get("characteristics"))
                if item is not None]
        # Validate complete indexed groups together; retain authored row order.
        iter_harmonized_values(rows)
        groups: dict[tuple[str, int], dict[str, Any]] = {}
        for key in tuple(channel):
            if not str(key).startswith("hz_"):
                continue
            item = channel.pop(key)
            field, role, index = parse_harmonized_key(str(key))
            group = groups.setdefault((field, index), {})
            if isinstance(item, Mapping):
                group.update(value=item.get("value"), id=item.get("id", item.get("term_accession_number")),
                             onto=item.get("onto", item.get("term_source_ref")), hierarchy_depth=item.get("hierarchy_depth"))
            else:
                group[role] = item
        raw_label = channel.pop("pre_hz_label", None)
        for (field, index), item in groups.items():
            if item.get("value") in (None, ""):
                raise MINiMLModelError(f"legacy harmonized companions for hz_{field} require a value")
            # Older private source payloads placed species evidence at channel level.
            # Preserve their explicit pre-harmonization label when it is available.
            if raw_label and field.startswith(("species", "organism")) and not any(
                row["name"] == "organism" for row in rows
            ):
                rows.append({"name": "organism", "value": str(raw_label)})
            depth = item.get("hierarchy_depth")
            harmonized = HarmonizedValue(
                field=field, value=str(item["value"]), index=index,
                term_source_ref=str(item["onto"]) if item.get("onto") not in (None, "") else None,
                term_accession_number=str(item["id"]) if item.get("id") not in (None, "") else None,
                hierarchy_depth=int(depth) if depth not in (None, "") else None,
            )
            existing = iter_harmonized_values(rows)
            if any(value.field == field and value.index == index for value in existing):
                harmonized = replace(
                    harmonized, index=next_harmonized_index(existing, field=field)
                )
            rows.extend(named_harmonized_rows([harmonized]))
        channel["characteristics"] = rows

    @classmethod
    def _fold_model(cls, package: dict[str, Any], model: Any) -> None:
        if not isinstance(model, Mapping):
            return
        series = package.get("series")
        if not isinstance(series, dict):
            return
        protocols = []
        for item in model.get("protocols", []) or []:
            if not isinstance(item, Mapping) or not item.get("name"):
                continue
            protocol: dict[str, Any] = {"name": str(item["name"])}
            if item.get("type"):
                protocol["type"] = {
                    "value": str(item["type"]),
                    **({"term_source_ref": item["type_term_source_ref"]} if item.get("type_term_source_ref") else {}),
                    **({"term_accession_number": item["type_term_accession_number"]} if item.get("type_term_accession_number") else {}),
                }
            for source, destination in (
                ("description", "description"),
                ("parameters", "parameters"),
                ("hardware", "hardware"),
                ("software", "software"),
                ("contact", "contacts"),
                ("performer", "performers"),
            ):
                if item.get(source):
                    protocol.setdefault(destination, []).extend(cls._text_items(item[source]))
                    if destination == "description":
                        protocol[destination] = str(item[source])
            protocols.append(protocol)
        if protocols:
            series["protocols"] = protocols
        declarations = model.get("declarations")
        if isinstance(declarations, Mapping):
            for old, new in (
                ("quality_control", "quality_controls"),
                ("replicate", "replicate_types"),
                ("normalization", "normalization_types"),
            ):
                values = [cls._declaration(item) for item in declarations.get(old, []) or []]
                if values:
                    series[new] = values
        paths = []
        unbound_annotations = []
        for item in model.get("assay_paths", []) or []:
            if not isinstance(item, Mapping):
                continue
            unbound = []
            steps = cls._assay_steps(item.get("steps"), unbound=unbound, source_row=item.get("row_index"))
            unbound_annotations.extend({
                **deepcopy(annotation),
                **({'row': item['row_index'] + 1} if isinstance(item.get('row_index'), int) else {}),
                **({'column': annotation['column_index'] + 1} if isinstance(annotation.get('column_index'), int) else {}),
                **{key: deepcopy(item[key]) for key in ('sdrf', 'row_index', 'sample_ref') if key in item},
            } for annotation in unbound)
            if item.get("sample_ref"):
                for step in steps:
                    if step.get("kind") in {"source", "sample", "assay", "scan"}:
                        step["sample_ref"] = item["sample_ref"]
            if steps:
                paths.append({
                    **({"document": str(item["sdrf"])} if item.get("sdrf") else {}),
                    "steps": steps,
                })
        if paths:
            series["assay_paths"] = paths
        if unbound_annotations:
            package.setdefault('extensions', {}).setdefault('magetab', {})['unbound_annotations'] = unbound_annotations

    @classmethod
    def _assay_steps(cls, values: Any, *, unbound=None, source_row=None) -> list[dict[str, Any]]:
        from .cells import has_cell_value
        result: list[dict[str, Any]] = []
        active_node = None
        last_assay = None
        current_application: dict[str, Any] | None = None
        last_named: dict[str, Any] | None = None
        last_ontology: dict[str, Any] | None = None
        comment_owner = None
        comment_unit_column = None
        comment_unit = None
        unbound_field = False
        header_kinds = {
            "source name": "source", "sample name": "sample", "extract name": "extract",
            "labeled extract name": "labeled_extract", "hybridization name": "hybridization",
            "assay name": "assay", "scan name": "scan", "normalization name": "normalization",
            "array data file": "array_data_file", "derived array data file": "derived_array_data_file",
            "array data matrix file": "array_data_matrix_file",
            "derived array data matrix file": "derived_array_data_matrix_file", "image file": "image_file",
        }
        entries = values if isinstance(values, list) else []

        def blank_owner_cell(position, fields):
            step = entries[position]
            if source_row is None or step.get('column_index') is None:
                return None
            for i in range(position + 1, len(entries)):
                other = entries[i]
                if other.get('kind') != 'field' or str(other.get('header', '')).casefold() not in fields:
                    break
                if has_cell_value(other.get('value')):
                    return [source_row + 1, step['column_index'] + 1]
            return None

        for position, step in enumerate(entries):
            if not isinstance(step, Mapping):
                continue
            kind = step.get("kind")
            if kind in {"protocol", "protocol_ref"}:
                comment_owner = comment_unit_column = comment_unit = None
                unbound_field = False
                active_node = None
                reference = str(step.get("value") or step.get("protocol_ref") or "").strip()
                cell = blank_owner_cell(position, {'term source ref', 'term accession number'}) if not reference else None
                if not reference and not cell:
                    current_application = None
                    last_named = None
                    last_ontology = None
                    continue
                current_application = {
                    "kind": "protocol_application",
                    "protocol_ref": reference,
                }
                if cell:
                    current_application["source_cell"] = cell
                for qualifier in ("term_source_ref", "term_accession_number"):
                    if step.get(qualifier):
                        current_application[qualifier] = str(step[qualifier])
                result.append(current_application)
                last_named = None
                last_ontology = current_application
                comment_owner = current_application
                continue
            if kind in {'node', 'file'}:
                active_node = current_application = last_named = last_ontology = None
                comment_owner = comment_unit_column = comment_unit = None
                unbound_field = False
                label = str(step.get('name') or step.get('header') or '').strip().casefold()
                node_kind = header_kinds.get(label)
                populated = has_cell_value(step.get('value'))
                cell = (blank_owner_cell(position, {'technology type', 'array design ref'})
                        if not populated and node_kind in {'assay', 'hybridization'} else None)
                if node_kind and (populated or cell):
                    active_node = {'kind': node_kind, 'name': str(step['value'])}
                    if cell:
                        active_node['source_cell'] = cell
                    if node_kind == 'sample':
                        active_node['sample_ref'] = str(step['value'])
                    if step.get('link'):
                        active_node['link'] = deepcopy(step['link'])
                    result.append(active_node)
                    comment_owner = active_node
                    if node_kind in {'assay', 'hybridization'}:
                        last_assay = active_node
                continue
            ontology_field = kind == 'field' and str(step.get('header','')).casefold() in {
                'material type', 'technology type', 'label'}
            # A blank attribute can still own populated qualifiers/comments.
            # Keep that exact occurrence, rather than dropping its ownership or
            # moving its annotations onto the previous populated attribute.
            owns_annotations = kind == 'attribute' and (step.get('_required') or any(has_cell_value(step.get(key)) for key in (
                'unit', 'term_source_ref', 'term_accession_number',
                'unit_term_source_ref', 'unit_term_accession_number',
            )))
            if kind == 'attribute' and not owns_annotations and not has_cell_value(step.get('value')):
                for index in range(position + 1, len(entries)):
                    following = entries[index]
                    if not isinstance(following, Mapping) or following.get('kind') not in {'comment', 'harmonized'}:
                        break
                    if has_cell_value(following.get('value')) or following.get('harmonized'):
                        owns_annotations = True
                        break
            if not has_cell_value(step.get('value')) and kind != 'harmonized' and not ontology_field and not owns_annotations:
                if kind == 'attribute':
                    last_named = last_ontology = None
                    comment_owner = comment_unit_column = comment_unit = None
                if unbound is not None and any(has_cell_value(step.get(key)) for key in (
                    'unit', 'term_source_ref', 'term_accession_number', 'unit_term_source_ref', 'unit_term_accession_number',
                )):
                    unbound.append(deepcopy(dict(step)))
                continue
            # Factor values describe the experiment row (MAGE-TAB 1.1), and
            # may follow empty optional file columns. Keep them on the last
            # explicit assay; never invent an assay or rebind other attributes.
            factor_node = active_node
            if kind == 'attribute' and step.get('attribute_type') == 'factor value' and factor_node is None:
                factor_node = last_assay
            if active_node is None and current_application is None and factor_node is None:
                if unbound is not None:
                    unbound.append(deepcopy(dict(step)))
                continue
            if kind == "harmonized":
                from .harmonization import HarmonizedValue, named_harmonized_rows
                item = dict(step["harmonized"])
                prefix = step["prefix"]
                if prefix == "comment" and last_named is not None and item["field"] == "unit":
                    unit = last_named.setdefault("unit", {"value": ""})
                    unit.update(HarmonizedValue(**item).to_mapping())
                elif prefix in {"parameter value", "factor value"} and last_named is not None:
                    last_named.update(HarmonizedValue(**item).to_mapping())
                elif prefix == "comment" and last_ontology is not None:
                    last_ontology.update(HarmonizedValue(**item).to_mapping())
                elif active_node is not None:
                    active_node.setdefault("characteristics", []).extend(named_harmonized_rows([HarmonizedValue(**item)]))
                continue
            if kind == "attribute":
                comment_owner = comment_unit_column = comment_unit = None
                unbound_field = False
                attribute = cls._legacy_attribute(step)
                if step.get("attribute_type") == "parameter value" and current_application is not None:
                    current_application.setdefault("parameter_values", []).append(attribute)
                elif factor_node is not None and step.get('attribute_type') != 'parameter value':
                    destination = "factor_values" if step.get("attribute_type") == "factor value" else "characteristics"
                    factor_node.setdefault(destination, []).append(attribute)
                else:
                    if unbound is not None:
                        unbound.append(deepcopy(dict(step)))
                    last_named = last_ontology = None
                    continue
                if unbound is not None and 'unit' not in attribute and any(
                    has_cell_value(step.get(key)) for key in ('unit_term_source_ref', 'unit_term_accession_number')
                ):
                    columns = {k:v for k,v in step.get('companion_columns', {}).items() if k.startswith('unit')}
                    unbound.append({
                        'kind':'unbound_unit', 'header':'Unit' + (f"[{step['unit_type']}]" if step.get('unit_type') else ''),
                        'value':deepcopy(step.get('unit', '')), 'column_index':columns.get('unit'),
                        'companion_columns':columns,
                        'parent_attribute':{k:deepcopy(step[k]) for k in ('kind','attribute_type','header','name','value','column_index') if k in step},
                        **{k:deepcopy(v) for k,v in step.items() if k.startswith('unit_')},
                    })
                last_named = attribute
                last_ontology = attribute
                comment_owner = attribute
                comment_unit_column = step.get('companion_columns', {}).get('unit')
                comment_unit = attribute.get('unit')
                continue
            if kind == "comment" and result:
                comment = {
                    "name": str(step.get("name") or step.get("header") or "comment"),
                    "value": str(step.get("value", "")),
                }
                if comment['name'].casefold() == 'file uri' and active_node is not None and active_node.get('kind', '').endswith('_file'):
                    active_node['link'] = {'value': comment['value']}
                    continue
                target = comment_owner
                if comment_unit_column is not None and step.get('column_index',-1)>comment_unit_column:
                    target = comment_unit
                if comment['name'] in {'msc_channel', 'msc_sample'} and active_node is not None:
                    target = active_node
                if target is None and active_node is not None and active_node['kind'] in {'source', 'sample'}:
                    if comment['name'].casefold() in {'ena_sample', 'biosd_sample', 'sample_characteristics', 'sample_source_name'}:
                        preceding = next((entries[i] for i in range(position - 1, -1, -1)
                                          if entries[i].get('kind') != 'comment'), {})
                        if str(preceding.get('header', '')).casefold() in {'provider', 'description'}:
                            target = active_node
                if target is None:
                    if unbound is not None:
                        unbound.append(deepcopy(dict(step)))
                    continue
                target.setdefault("comments", []).append(comment)
                continue
            if kind == "field" and result:
                header = str(step.get("header") or step.get("name") or "").strip().casefold()
                if re.fullmatch(r'unit(?:\[.*])?', header) and (last_named is not None or comment_unit_column is not None):
                    if unbound is not None:
                        unbound.append(deepcopy(dict(step)))
                    last_named = last_ontology = comment_owner = comment_unit_column = comment_unit = None
                    unbound_field = True
                    continue
                if current_application is not None and header == "performer":
                    current_application["performer"] = str(step.get("value", ""))
                elif current_application is not None and header == "date":
                    current_application["date"] = str(step.get("value", ""))
                elif header == "term source ref" and last_ontology is not None:
                    last_ontology["term_source_ref"] = str(step.get("value", ""))
                elif header == "term accession number" and last_ontology is not None:
                    last_ontology["term_accession_number"] = str(step.get("value", ""))
                elif active_node is not None:
                    comment_unit_column = comment_unit = None
                    last_named = None
                    destination = {'material type':'material_type','technology type':'technology_type','label':'label'}.get(header)
                    if (destination and destination in active_node) or (unbound_field and header in {'term source ref','term accession number','unit'}):
                        if unbound is not None:
                            unbound.append(deepcopy(dict(step)))
                        last_ontology = comment_owner = None
                        unbound_field = True
                    else:
                        last_ontology = cls._attach_node_field(active_node, step)
                        comment_owner = last_ontology
                        unbound_field = False
                continue
        return result

    @classmethod
    def _attach_node_field(cls, node: dict[str, Any], item: Mapping[str, Any]) -> dict[str, Any] | None:
        header = str(item.get("header") or item.get("name") or "").strip().casefold()
        value = str(item.get("value", ""))
        ontology = cls._ontology_value(value)
        if item.get("term_source_ref"):
            ontology["term_source_ref"] = item["term_source_ref"]
        if item.get("term_accession_number"):
            ontology["term_accession_number"] = item["term_accession_number"]
        destinations = {
            "provider": "provider",
            "description": "description",
            "material type": "material_type",
            "label": "label",
            "technology type": "technology_type",
        }
        destination = destinations.get(header)
        if destination in {"material_type", "label", "technology_type"}:
            node[destination] = ontology
            return ontology
        elif destination:
            node[destination] = value
        elif header == "array design ref":
            node["array_design_ref"] = {"ref": value}
            return node["array_design_ref"]
        else:
            node.setdefault("comments", []).append({
                "name": str(item.get("header") or item.get("name") or "field"),
                "value": value,
            })
        return None

    @classmethod
    def _legacy_attribute(cls, item: Mapping[str, Any]) -> dict[str, Any]:
        from .cells import has_cell_value
        result = {
            "name": str(item.get("name", "")),
            "value": str(item.get("value", "")),
        }
        if item.get("term_source_ref"):
            result["term_source_ref"] = item["term_source_ref"]
        if item.get("term_accession_number"):
            result["term_accession_number"] = item["term_accession_number"]
        has_unit = has_cell_value(item.get("unit")) or (item.get("unit_type") and any(
            has_cell_value(item.get(k)) for k in ("unit_term_source_ref", "unit_term_accession_number")))
        if has_unit:
            unit: dict[str, Any] = {"value": str(item["unit"])}
            if item.get("unit_term_source_ref"):
                unit["term_source_ref"] = item["unit_term_source_ref"]
            if item.get("unit_term_accession_number"):
                unit["term_accession_number"] = item["unit_term_accession_number"]
            harmonized = cls._legacy_harmonized_value(item, "unit")
            if harmonized:
                unit.update(harmonized.to_mapping())
            result["unit"] = unit
        if has_unit and item.get("unit_type"):
            result["unit_type"] = str(item["unit_type"])
        if item.get("qualifier"):
            result["qualifier"] = str(item["qualifier"])
        harmonized = cls._legacy_harmonized_value(item, "value")
        if harmonized:
            result.update(harmonized.to_mapping())
        return result

    @staticmethod
    def _legacy_harmonized_value(item: Mapping[str, Any], prefix: str) -> HarmonizedValue | None:
        value = item.get(f"hz_{prefix}")
        if value in (None, ""):
            return None
        depth = item.get(f"hz_{prefix}_hierarchy_depth")
        return HarmonizedValue(
            field=str(item.get("hz_field") or prefix), value=str(value),
            term_source_ref=item.get(f"hz_{prefix}_onto"),
            term_accession_number=item.get(f"hz_{prefix}_id"),
            hierarchy_depth=int(depth) if depth is not None else None,
        )

    @classmethod
    def _declaration(cls, value: Any) -> dict[str, Any]:
        if not isinstance(value, Mapping):
            return {"value": str(value)}
        return {
            "value": str(value.get("value", "")),
            **({"term_source_ref": value["term_source_ref"]} if value.get("term_source_ref") else {}),
            **({"term_accession_number": value["term_accession_number"]} if value.get("term_accession_number") else {}),
        }

    @classmethod
    def _named_value(cls, value: Any) -> dict[str, Any]:
        if isinstance(value, Mapping):
            name = value.get("name", value.get("tag"))
            result = {"name": str(name or "unspecified"), "value": str(value.get("value", ""))}
            if str(name).startswith("hz_") and parse_harmonized_key(str(name))[1] == "hierarchy_depth":
                depth = value.get("value")
                result["value"] = int(depth) if isinstance(depth, str) else depth
            for key in ("term_source_ref", "term_accession_number", "unit", "comments", "qualifier", "unit_type"):
                if value.get(key) is not None:
                    result[key] = deepcopy(value[key])
            result.update({str(key): deepcopy(item) for key, item in value.items() if str(key).startswith("hz_")})
            return result
        return {"name": "unspecified", "value": str(value)}

    @staticmethod
    def _ontology_value(value: Any) -> dict[str, Any]:
        return deepcopy(dict(value)) if isinstance(value, Mapping) else {"value": str(value)}

    @staticmethod
    def _items(value: Any) -> list[Any]:
        if value is None:
            return []
        return list(value) if isinstance(value, (list, tuple)) else [value]

    @classmethod
    def _text_items(cls, value: Any) -> list[str]:
        return [part.strip() for item in cls._items(value) for part in str(item).split(";") if part.strip()]

    @classmethod
    def _mappings(cls, value: Any) -> list[dict[str, Any]]:
        return [item for item in cls._items(value) if isinstance(item, dict)]

    @classmethod
    def _remove_positions(cls, value: Any) -> None:
        for item in cls._mappings(value):
            item.pop("position", None)

    @classmethod
    def _sort_positioned(cls, value: Any) -> list[Any]:
        items = cls._items(value)
        positioned = sorted(
            enumerate(items),
            key=lambda pair: cls._position_key(pair[1], pair[0]),
        )
        return [item for _index, item in positioned]

    @staticmethod
    def _position_key(item: Any, fallback: int) -> tuple[int, int]:
        if isinstance(item, Mapping) and item.get("position") not in (None, ""):
            try:
                return (0, int(item["position"]))
            except (TypeError, ValueError):
                pass
        return (1, fallback)

    @classmethod
    def _normalize_inline_contributors(cls, owner: dict[str, Any]) -> None:
        for key in ("contributor", "contact"):
            if key not in owner:
                continue
            ordered = cls._sort_positioned(owner.get(key))
            for item in cls._mappings(ordered):
                item.pop("position", None)
            owner[key] = ordered


__all__ = ["MINiMLMigrationResult", "MINiMLV1Migrator"]
