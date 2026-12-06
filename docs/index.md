<!--
Authors

Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
https://github.com/jaychowcl
https://saezlab.org
https://www.ebi.ac.uk/about/teams/functional-genomics/
-->
# Documentation index

Use the [README](../README.md) for installation and first use. For onboarding,
read [Architecture](codebase.md#architecture), [OOP design](codebase.md#oop-design),
then one [workflow](codebase.md#principal-workflows). This index routes into the
canonical handoff by stable anchor, purpose and search keywords.

## Curator guide

Install or update MSC, convert a study and open its IDF and SDRF with the [short curator guide](curators-guide.md) or [Word handout](curators-guide.docx).
The [curator reference](curators-reference.md) covers warnings, missing information, archive examples and platform selection. For GEO series files in the IDF, ENA submitted filenames on SDRF runs, processed files, native scope and optional row repair, see [source-preserving curator exports](curators-reference.md#source-preserving-curator).

## Canonical routes

- id: geo-source-fidelity
  title: GEO source fidelity and derived-file export exclusion
  anchor: geo-source-fidelity
  purpose: Explicit GEO annotations, additive enrichment, retained text, curator boundaries, detached file projection and intentional output migration.
  keywords: source validators, single XML parse, measured archive guards, preparation recovery, verbatim, tissue, organism part, replicate, inferred factors, chemistry, barcode, derived files, raw files, TSV, submission date, text_normalization_suggestion
  link: [Open section](codebase.md#geo-source-fidelity)

- id: magetab-export-performance
  title: MAGE-TAB export measurements and reuse
  anchor: magetab-export-performance
  purpose: Export-only stage measurements, validated private view, scoped sample/path indexes, injected-collaborator fidelity boundaries and memory interpretation.
  keywords: projection, package resolution, protocols, compatibility neighborhoods, non-transitive, sparse definitions, file projection, sample source indexes, file locations, canonical assay paths, single SDRF render, preparation audit, column planning, inclusive, exclusive, CPU, peak RSS
  link: [Open section](codebase.md#magetab-export-performance)

- id: unified-cli
  title: Unified conversion command
  anchor: unified-cli
  purpose: Terminal entrypoint, complete flag reference, summaries, reports, exit codes and publication safeguards.
  keywords: msc-convert, CLI, out-type, enrichment, expand-studies, report-json, reserved_paths, current directory, relative SDRF path, ambiguous_companion
  link: [Open section](codebase.md#unified-cli)

- id: unified-cli-guide
  title: Curator guide
  anchor: unified-cli-guide
  purpose: Short Markdown and Word guides for installing or updating MSC and converting a study, with a reference for warnings, archive examples and platform selection.
  keywords: msc-convert, installation, upgrade, GEO, ArrayExpress, SRA, ENA, DDBJ, MAGETAB, platform-handler, magetab-view, curator SDRF, FASTQ inventory, Unclassified File, Array Data File, Agilent Feature Extraction, msc_sample, msc_channel, GSE351836, AEExperimentType, original IDF and SDRF, ENA fallback
  link: [Open section](codebase.md#unified-cli-guide); [Choosing the SDRF view](curators-reference.md#magetab-curator-view)

- id: unified-converter
  title: Unified converter API
  anchor: unified-converter
  purpose: Common Python conversion API, explicit handler and route contracts, supported sources and destinations, and explicit services and MSC 9 migration.
  keywords: Converter, InputSpec, ConversionBatchResult, in_type, PreparationPolicy, RuntimeOptions, loaded data, provider routing, superclass
  link: [Open section](codebase.md#unified-converter)

- id: unified-inputs
  title: Unified input handlers and discovery
  anchor: unified-inputs
  purpose: Defensive accession, package, XML, record, MAGE-TAB, expression, directory and companion handling.
  keywords: probe, validate, load, StudyRecords, ambiguity, symlinks, bounded, remote policy, INSDC, forced type, equal or ancestor output directory
  link: [Open section](codebase.md#unified-inputs)

- id: unified-manifest
  title: Versioned input manifest
  anchor: unified-manifest
  purpose: Version 2.0 schema, preparation replacement, relative paths, ordered inputs, explicit bindings and option precedence.
  keywords: input_manifest, sources, companions, metadata, input_options, output_options, overrides
  link: [Open section](codebase.md#unified-manifest)

- id: unified-routes
  title: Unified routes and settings
  anchor: unified-routes
  purpose: Registered destination capabilities, stage-specific options, raw processing permission, reference requirements and scientific defaults.
  keywords: ROUTES, allow_processing, orientation, partial, enrichment, replacement_profile, memory, no matrix combination
  link: [Open section](codebase.md#unified-routes)

- id: unified-preparation
  title: Enrichment presets and study expansion
  anchor: unified-preparation
  purpose: Simple options, standard/curators/off presets, independent family expansion, explicit operation-scoped retrieval and MSC 9 controls.
  keywords: enrichment, standard, curators, off, expand_studies, SuperSeries, BioProject, read study, related experiment, deduplication, execution_profile
  link: [Open section](codebase.md#unified-preparation)

- id: magetab-row-factors
  title: SDRF column ordering, row factors and optional files
  anchor: magetab-row-factors
  purpose: Order Description before Material Type within its owning block, retain terminal factors and preserve values across blank optional nodes.
  keywords: Description, Material Type, SDRFRenderer, column order, sparse rows, field ownership, Factor Value, optional file, row variables, round trip, Visium, GeoMx, ChIP-seq
  link: [Open section](codebase.md#magetab-row-factors)

- id: unified-results
  recovery: Structured provider_issue reasons and operations, including BioSamples/PMC identities, safe errors, retry_at, per-item RequestMetrics and cumulative Converter.metrics support whole-conversion checkpoints and automatic consumer recovery.
  title: Unified outcomes and publication
  anchor: unified-results
  purpose: In-memory payloads, status axes, exact outfile, bundle outdir, collisions, aggregation and failure continuation.
  keywords: artifacts, payload, diagnostics, fail_fast, overwrite, atomic, completeness, validation, provenance
  link: [Open section](codebase.md#unified-results)

- id: unified-compatibility
  title: Unified compatibility and tests
  anchor: unified-compatibility
  purpose: Loaded-data adapters, injected services, lazy dependencies, provenance identity and offline acceptance.
  keywords: convert_loaded, project_loaded, decode, canonical SHA256, legacy CLI, TDD, fake pipeline, presets, provider matrix
  link: [Open section](codebase.md#unified-compatibility)

- id: architecture
  title: Architecture
  anchor: architecture
  purpose: Start here for MSC 8 purpose, subsystem ownership and the whole-system map.
  keywords: MSC 8, architecture, converters, source, model, output
  link: [Open section](codebase.md#architecture)

- id: system-context-and-boundaries
  title: System context and boundaries
  anchor: system-context-and-boundaries
  purpose: Maps actors, external services, trust/process boundaries, and failure ownership.
  keywords: boundary, GEO FTP, NCBI, ENA, PubMed, OLS, BioStudies, filesystem, Nextflow, Docker, Atlas v1
  link: [Open section](codebase.md#system-context-and-boundaries)

- id: architectural-decisions
  title: Architectural decisions
  anchor: architectural-decisions
  purpose: Records evidence-backed decisions and observed design choices with consequences.
  keywords: decision, rationale, evidence, CLI, MAGE-TAB, projectors, rootless
  link: [Open section](codebase.md#architectural-decisions)

- id: design-invariants-and-expectations
  title: Design invariants and expectations
  anchor: design-invariants-and-expectations
  purpose: Defines compatibility, validation, lifecycle, security, overwrite, and failure rules.
  keywords: invariant, validation, compatibility, precedence, overwrite, logging, partial, rootless
  link: [Open section](codebase.md#design-invariants-and-expectations)

- id: proposed-enriched-miniml-core
  title: Enriched MINiML-compatible core
  anchor: proposed-enriched-miniml-core
  purpose: Defines MSC MINiML 3.0 protocols, assay paths, occurrence-local hz groups, units, provenance, document-scoped SDRF ordering, migration, and semantic MAGE-TAB boundaries.
  keywords: MSC MINiML 3.0, MAGE-TAB, hz fields, harmonized value, canonical IDF labels, units, factors, protocols, assay paths, v3-only boundary, semantic round trip
  link: [Open section](codebase.md#proposed-enriched-miniml-core)

- id: data-contracts
  title: Data contracts and preservation
  anchor: data-contracts
  purpose: Distinguish canonical metadata, export schemas, provenance and round-trip guarantees.
  keywords: MINiML 3, patch 3.1, Atlas 1, H5AD 2, assay 3, transport 1, hz, provenance
  link: [Open section](codebase.md#data-contracts)

- id: component-relationships-and-data-flow
  title: Component relationships and data flow
  anchor: component-relationships-and-data-flow
  purpose: Shows control/data exchange, ownership, lifecycle, and failure propagation.
  keywords: relationship, data flow, converter, fetcher, parser, projector, NFCoreRunner, Atlas
  link: [Open section](codebase.md#component-relationships-and-data-flow)

- id: oop-design
  title: Design and object relationships
  anchor: oop-design
  purpose: Understand class composition, inheritance, protocols, injected collaborators and state ownership.
  keywords: OOP, design, classes, inheritance, composition, lifecycle, dependency injection
  link: [Open section](codebase.md#oop-design)

- id: entrypoints-and-interfaces
  title: Entrypoints and interfaces
  anchor: entrypoints-and-interfaces
  purpose: Inventories supported CLI, Python, Docker, Compose, and operational interfaces.
  keywords: entrypoint, CLI, Python, Docker, Compose, geo2ae, geo2json, json2ae, ae2json, json2h5ad, json2tsv, json2obs
  link: [Open section](codebase.md#entrypoints-and-interfaces)

- id: orchestrators-and-core-types
  title: Orchestrators and core types
  anchor: orchestrators-and-core-types
  purpose: Explains state ownership and responsibilities of converters, constructors, planners, runners, and fetchers.
  keywords: orchestrator, AEConstructor, AEParser, JSON2H5ADConverter, DatasetCombinationPolicy, scientific compatibility, JSON2DelimitedConverter, RateLimitedRequester
  link: [Open section](codebase.md#orchestrators-and-core-types)

- id: public-api-reference
  title: Public API reference
  anchor: public-api-reference
  purpose: Read the major integration contracts before looking up exact source signatures.
  keywords: converter, model, projector, validation, constructor, failure, side effects
  link: [Open section](codebase.md#public-api-reference)

- id: atlas-v1-reader
  title: Atlas v1 reader facade
  anchor: atlas-v1-reader
  purpose: Defines the standalone versioned wire reader, dataset adaptation, warnings, v1 rejection, and dependency boundary.
  keywords: AtlasV1Reader, AtlasV1Error, schema_version, golden fixture, harmonized, status 2.0, metadata.packages, DatasetPackageGroup, standalone, no dependency
  link: [Open section](codebase.md#atlas-v1-reader)

- id: principal-workflows
  title: Principal workflows
  anchor: principal-workflows
  purpose: Choose a conversion or legacy import flow and trace validation through terminal outcomes.
  keywords: unified API, nine converters, eleven commands, workflow, stages, failure, pseudocode
  link: [Open section](codebase.md#principal-workflows)

- id: workflow-geo2ae
  title: geo2ae: GEO to MAGE-TAB
  anchor: workflow-geo2ae
  purpose: Traces GEO retrieval, parsing, enrichment, construction, writing, and errors.
  keywords: geo2ae, GSE, GEO FTP, MINiML, AEConstructor, IDF, SDRF
  link: [Open section](codebase.md#workflow-geo2ae)

- id: workflow-geo2json
  title: geo2json: GEO to parsed JSON
  anchor: workflow-geo2json
  purpose: Traces GEO-to-JSON parsing, guarded direct-parent publication inheritance, optional enrichment, writing, and errors.
  keywords: geo2json, GSE, GEOParser, contributor order, PYTHONHASHSEED, GSE60450, parent publication, SubSeries, SuperSeries, reciprocal, PubMed, publication_inheritance, RelatedSeriesParseResult, related series, degraded, partial, safe error, enrichment, JSON
  link: [Open section](codebase.md#workflow-geo2json)

- id: workflow-json2ae
  title: json2ae: MINiML/Atlas v1 JSON to MAGE-TAB
  anchor: workflow-json2ae
  purpose: Traces native MINiML or canonical Atlas v1 loading, filtering, validation, enrichment, typed semantic MAGE-TAB reconstruction, and writing.
  keywords: json2ae, JSON, Atlas v1, harmonized, warning, MAGE-TAB, canonical IDF labels, publication status, protocol ontology, required protocol completion, blank protocols, round trip, overlay, IDF, SDRF
  link: [Open section](codebase.md#workflow-json2ae)

- id: required-protocol-completion
  title: Required blank protocol definitions and workflow references
  anchor: required-protocol-completion
  purpose: Defines automatic per-workflow collection/sequencing completion, preserved authored procedures, blank placeholders, identity allocation, routing and placement audits.
  keywords: sample collection protocol, nucleic acid sequencing protocol, required, missing, blank, IDF, SDRF, Protocol REF, explicit protocols, assay paths, EFO_0005518, EFO_0004170, json2ae, geo2ae
  link: [Open section](codebase.md#required-protocol-completion)

- id: workflow-ae2json
  title: ae2json: MAGE-TAB to parsed JSON
  anchor: workflow-ae2json
  purpose: Traces bounded local, HTTPS and BioStudies loading, classified source errors, verified ENA fallback and valid partial output.
  keywords: ae2json, BioStudies, E-MTAB-16245, E-MTAB-13162, ERP185477, ERP149729, source_inaccessible, source_not_found, missing_idf, ambiguous_idf, provider_response_invalid, verified ENA fallback, source_fallback, archive_verification, original_http_status, alias search, partial output, pagination, IDF, SDRF, AEParser, Submitted Name
  link: [Open section](codebase.md#workflow-ae2json)

- id: workflow-json2h5ad
  title: json2h5ad: MINiML/Atlas v1 JSON to H5AD
  anchor: workflow-json2h5ad
  purpose: Traces grouping, asset planning, raw/processed paths, sample projection, catalogue-only publication, fail-closed compatibility evidence, and partial failures.
  keywords: json2h5ad, Atlas, MINiML, SourcePlanner, DatasetCombinationPolicy, per-sample catalogue, no expression integration, Entrez, gene symbol, all unknown evidence, memory report, admission, force memory, 70 percent, 90 percent, sequential durable checkpoint, scope index, asset performance, typed annotations, organism, reference, modality, feature namespace, deprecated allow unverified combination, msc_miniml, packages_json, ConversionResult, BatchConversionResult, nf-core, AnnData, lazy Scanpy, processed checkpoint, resume
  link: [Open section](codebase.md#workflow-json2h5ad)

- id: workflow-json2tsv
  title: json2tsv: MINiML/Atlas JSON to sample manifest
  anchor: workflow-json2tsv
  purpose: Traces grouping, projection, fail-closed validation, ordering, and TSV output.
  keywords: json2tsv, Atlas, projector, package_source, metadata_service, manifest injection, TabularConversionResult, allow_invalid
  link: [Open section](codebase.md#workflow-json2tsv)

- id: workflow-json2obs
  title: json2obs: MINiML/Atlas JSON to AnnData metadata
  anchor: workflow-json2obs
  purpose: Traces catalogue-backed observation-row aggregation without expression integration, single-sample var, and typed sample-namespaced uns publication.
  keywords: json2obs, obs CSV, row aggregation, no matrix combination, backed read, single-sample var CSV, sample-namespaced uns JSON, cell_id, feature_id, atomic, partial, memory admission, force memory, processed checkpoint, resume
  link: [Open section](codebase.md#workflow-json2obs)

- id: workflow-miniml-migrate
  title: miniml-migrate: explicit legacy source import
  anchor: workflow-miniml-migrate
  purpose: Import supported legacy source JSON directly as v3, including validation and overwrite behavior.
  keywords: miniml-migrate, MINiMLV1Migrator, unversioned, 1.0, v2 rejected, diagnostics
  link: [Open section](codebase.md#workflow-miniml-migrate)

- id: extension-and-change-guidance
  title: Extension and change guidance
  anchor: extension-and-change-guidance
  purpose: Defines supported extension patterns, compatibility concerns, and required tests.
  keywords: extension, projector, platform handler, asset, service, round trip, tests
  link: [Open section](codebase.md#extension-and-change-guidance)

- id: insdc-provider-reference-material
  title: INSDC provider reference material
  anchor: insdc-provider-reference-material
  purpose: Routes the vendored SRA/ENA schemas, endpoint contracts, catalogues, fixture chains, integrity manifests, MSC field-consumption boundary, and checklist availability evidence for future converter design.
  keywords: SRA, ENA, INSDC, XSD, OpenAPI, EInfo, BioSample, BioProject, PubMed, Portal, Browser, Xref, taxonomy, checklist, expected fields, manifest, sra2json, ena2json, MAGE-TAB
  link: [Open section](codebase.md#insdc-provider-reference-material)

- id: project-purpose-and-layout
  title: Project Purpose And Layout
  anchor: project-purpose-and-layout
  purpose: Explain project purpose and layout and its implementation boundaries.
  keywords: project purpose, layout
  link: [Open section](codebase.md#project-purpose-and-layout)

- id: configuration
  title: Configuration
  anchor: configuration
  purpose: Configure resources, handlers, assets, references, profiles, logging and runtime precedence.
  keywords: configuration, environment, platform handlers, manifest, params, Nextflow, replacement_profile
  link: [Open section](codebase.md#configuration)

- id: cli
  title: CLI reference
  anchor: cli
  purpose: Look up every argument, alias, default and mutually exclusive option for all eight commands.
  keywords: CLI, flags, argparse, geo2json, geo2ae, json2ae, ae2json, json2tsv, json2h5ad, json2obs, miniml-migrate
  link: [Open section](codebase.md#cli)

- id: python-api-guide
  title: Python API guide
  anchor: python-api-guide
  purpose: Use the converters through Python with concrete examples and result contracts.
  keywords: Python, convert, convert_source, export_manifest, typed packages, results
  link: [Open section](codebase.md#python-api-guide)

- id: production-metadata-service
  title: Production metadata container, HTTP API and UI handoff
  anchor: production-metadata-service
  purpose: Run the four-format CLI and public job API, integrate a frontend and verify the release offline.
  keywords: production, Docker image, HTTP, OpenAPI, SQLite, token, expiry, private download, sample CSV, sample TSV, IDF, SDRF, receipt, UI specification, job queue
  link: [Service architecture](codebase.md#production-metadata-service) · [Workflows and settings](production-workflows.md) · [UI spec](production-ui-spec.md)

- id: docker-guide
  title: Docker guide
  anchor: docker-guide
  purpose: Build metadata or full images and run the supported rootless Compose workflow.
  keywords: Docker, metadata target, full target, Compose, mount, daemon, nfcore-runner, installation
  link: [Open section](codebase.md#docker-guide)

- id: request-helper
  title: Service-aware request policy, aggregate limits and streamed-response ownership
  anchor: request-helper
  purpose: Defines URL-specific provider defaults, shared service budgets and NCBI aliases, cross-process cooldowns, in-flight limits, conversion-scoped connection pools, retries, redirects, and safe telemetry.
  keywords: SCIENTIFIC_PROVIDER_SHARED_LIMITS, provider_request_policy, shared_start_interval, metadata_response_timeout_seconds, response_deadline, body_transfer, streamed body retries, AttemptAllowance, HTTP Session, connection pooling, cookie isolation, transport_scope, RateLimitedRequester, HostRequestGate, HostRequestCooldownDeferred, slot, lease, model concurrency, RequestSettings, request_delay, NCBIApplicationIdentity, tool, email, api_key, ENA, BioSamples, BioStudies, hostname, flock, Retry-After, max_inline_wait, jitter, provider_attempts, retry_count, rate_wait_seconds, 403, 429
  link: [Open section](codebase.md#request-helper)

- id: runtime-behavior
  title: Runtime Behavior
  anchor: runtime-behavior
  purpose: Find Python 3.12 requirements, package dependencies, installation extras and runtime boundaries.
  keywords: MSC 8, Python 3.12, installation, requirements.txt, pyproject.toml, dependencies, packaging, Nextflow, Docker
  link: [Open section](codebase.md#runtime-behavior)

- id: end-to-end-geo2ae-flow
  title: GEO to MAGE-TAB
  anchor: end-to-end-geo2ae-flow
  purpose: Explain geo to mage-tab and its implementation boundaries.
  keywords: geo to mage-tab
  link: [Open section](codebase.md#end-to-end-geo2ae-flow)

- id: end-to-end-json2ae-flow
  title: JSON to MAGE-TAB
  anchor: end-to-end-json2ae-flow
  purpose: Explain json to mage-tab and its implementation boundaries.
  keywords: json to mage-tab
  link: [Open section](codebase.md#end-to-end-json2ae-flow)

- id: end-to-end-ae2json-flow
  title: End-To-End ae2json Flow
  anchor: end-to-end-ae2json-flow
  purpose: Explain end-to-end ae2json flow and its implementation boundaries.
  keywords: end-to-end ae2json flow
  link: [Open section](codebase.md#end-to-end-ae2json-flow)

- id: geo2json-vs-ae2json
  title: geo2json Versus ae2json
  anchor: geo2json-vs-ae2json
  purpose: Explain geo2json versus ae2json and its implementation boundaries.
  keywords: geo2json versus ae2json
  link: [Open section](codebase.md#geo2json-vs-ae2json)

- id: json2h5ad-flow
  title: End-To-End json2h5ad Flow
  anchor: json2h5ad-flow
  purpose: Explain end-to-end json2h5ad flow and its implementation boundaries.
  keywords: end-to-end json2h5ad flow
  link: [Open section](codebase.md#json2h5ad-flow)

- id: h5ad-metadata-schema-v1
  title: H5AD metadata schema 2.0
  anchor: h5ad-metadata-schema-v1
  purpose: Defines canonical dotted observation columns, normalized sample values, schema markers, source-column treatment, and globally unique observation identifiers.
  keywords: H5AD, schema 1.0, obs, msc_metadata, msc_assay, typed annotations, assay parameters, sample_values, canonical columns, multivalue, observation ID
  link: [Open section](codebase.md#h5ad-metadata-schema-v1)

- id: json2tabular-flow
  title: End-To-End json2tsv Manifest Flow
  anchor: json2tabular-flow
  purpose: Explain end-to-end json2tsv manifest flow and its implementation boundaries.
  keywords: end-to-end json2tsv manifest flow
  link: [Open section](codebase.md#json2tabular-flow)

- id: reference-annotation-flow
  title: Reference And Annotation Flow
  anchor: reference-annotation-flow
  purpose: Explains FASTA/GTF/GFF validation, conversion, precedence, and provenance.
  keywords: genome, FASTA, GTF, GFF3, gffread, annotation, checksum
  link: [Open section](codebase.md#reference-annotation-flow)

- id: rootless-json2h5ad-runtime
  title: Rootless json2h5ad Runtime
  anchor: rootless-json2h5ad-runtime
  purpose: Documents the hardened Docker/Nextflow process boundary and filesystem contract.
  keywords: rootless, Docker, Compose, socket, ACL, Nextflow, noexec
  link: [Open section](codebase.md#rootless-json2h5ad-runtime)

- id: rootless-acceptance-2026-07-31
  title: Rootless acceptance evidence — 2026-07-31
  anchor: rootless-acceptance-2026-07-31
  purpose: Routes to the successful pinned nf-core rootless acceptance summary and its portable report.
  keywords: rootless, acceptance, rnaseq 3.26.0, scrnaseq 4.2.0, H5AD, return code 0
  link: [Open section](codebase.md#rootless-acceptance-2026-07-31)

- id: parsed-miniml-data-shape
  title: Parsed MINiML data shape
  anchor: parsed-miniml-data-shape
  purpose: Defines the internal JSON package shape shared by converter workflows.
  keywords: MINiML, JSON, package, series, sample, platform, enrichment
  link: [Open section](codebase.md#parsed-miniml-data-shape)

- id: miniml-package-model
  title: MSC MINiML 3.0 package API
  anchor: miniml-package-model
  purpose: Understand immutable v3 entities, codecs, diagnostics, hz groups and retained source-bound patches.
  keywords: MINiMLPackage, MINiMLCodec, strict, hz, patch 3.1, source evidence, extensions, immutable children, OntologyValue comments, field ownership, array reference comments
  link: [Open section](codebase.md#miniml-package-model)

- id: workflow-details
  title: Workflow Details
  anchor: workflow-details
  purpose: Explain workflow details and its implementation boundaries.
  keywords: workflow details
  link: [Open section](codebase.md#workflow-details)

- id: public-api-and-callable-reference
  title: Public API and callable reference
  anchor: public-api-and-callable-reference
  purpose: Look up every public-named production definition, constructor, method and property with source links.
  keywords: API, signature, callable, class, protocol, fields, methods, helpers
  link: [Open section](codebase.md#public-api-and-callable-reference)

- id: package-exports
  title: Owning-package exports
  anchor: package-exports
  purpose: Find explicit package exports and the defining modules behind lazy facades.
  keywords: __all__, owning package, converters, sources, expression, miniml, metadata, magetab
  link: [Open section](codebase.md#package-exports)

- id: maintenance-notes
  title: Maintenance Notes
  anchor: maintenance-notes
  purpose: Explain maintenance notes and its implementation boundaries.
  keywords: maintenance notes
  link: [Open section](codebase.md#maintenance-notes)

- id: harmonization-overrides
  title: Converter-owned replacement profiles
  anchor: harmonization-overrides
  purpose: Apply explicit converter replacement profiles while retaining source and harmonized evidence.
  keywords: replacement_profile, hz, fallback, invalid profile, copy, envelope rejection, provenance
  link: [Open section](codebase.md#harmonization-overrides)

- id: test-plan
  title: Test Plan
  anchor: test-plan
  purpose: Choose current offline validation commands and find the tests protecting each subsystem.
  keywords: pytest, quick, --full, acceptance, archive tests, shared builders, coverage consolidation, offline, e2e, CLI, documentation, import, source, projection, integration
  link: [Open section](codebase.md#test-plan)

- id: live-api-provider-contracts
  title: Live API provider contracts
  anchor: live-api-provider-contracts
  purpose: Owns opt-in PubMed, SRA/ENA, and BioStudies provider checks.
  keywords: live_api, PubMed, SRA, ENA, BioStudies, pagination, no retries
  link: [Open section](codebase.md#live-api-provider-contracts)

- id: durable-artifact-publication
  title: Durable artifact publication
  anchor: durable-artifact-publication
  purpose: Defines immutable generations, the atomic current pointer, compatibility views, digest validation, and recovery failures.
  keywords: artifact, generation, current.json, fsync, rollback, recovery, bundle pointer
  link: [Open section](codebase.md#durable-artifact-publication)

- id: neutral-ae-construction-state
  title: Neutral AE construction state
  anchor: neutral-ae-construction-state
  purpose: Defines the one-way ProtocolRegistry and technology-detection dependency shared by IDF and SDRF construction.
  keywords: ae_common, ProtocolRegistry, technology detection, SDRFConstructor, AEConstructor, import cycle
  link: [Open section](codebase.md#neutral-ae-construction-state)

- id: conversion-logging
  title: Conversion logging and progress
  anchor: conversion-logging
  purpose: Explain provider cause grouping, curation counts/examples, safe DEBUG frames, logging failures, levels, progress and stdout/stderr contracts.
  keywords: logging, progress, auto, plain, off, DEBUG, INFO, WARNING, ERROR, verbose, quiet, curation, log-file-level, log-format, JSONL, heartbeat, run_id, correlation_id, reporting_failed, partial output, technical details for support, source_no_public_records, protocol_unlinked
  link: [Open section](codebase.md#conversion-logging)

- id: curation-assessment
  title: Final metadata curation assessment
  anchor: curation-assessment
  purpose: Network-free final-package checklist, additive advisory diagnostics and lookup evidence without changing scientific output or conversion status.
  keywords: curator warnings, missing metadata, reported_unknown, publication, PubMed, contacts, characteristics, factors, protocols, assays, run identifiers, scan alias, assay path index, lookup_no_match, CurationContext, report-json, verbose, study literature link, select_citations, publication_conflict, publication_unrepresented, invalid_doi, msc_doi_review, probable_duplicate, msc_identity.same_as
  link: [Implementation](codebase.md#curation-assessment); [Curator review steps](curators-reference.md#curation-warnings)

- id: operational-events-v1
  title: Operational events v1
  anchor: operational-events-v1
  purpose: Shared redacted events, unified/standalone conversion stages, retrieval/cache counters, heartbeats and JSON/Prometheus metrics.
  keywords: OperationalEventEmitter, schema 1.0, JSONL, logging, redaction, metrics, Prometheus, RateLimitedRequester
  link: [Open section](codebase.md#operational-events-v1)

- id: runtime-contracts-v2
  title: Runtime contracts v2
  anchor: runtime-contracts-v2
  purpose: Defines independent status axes, safe error serialization, standard/large disk and RAM profiles, explicit overrides, memory admission, and disk preflight.
  keywords: status 2.0, execution, completeness, evidence confidence, validation, publication, SafeErrorEnvelope, Diagnostic, action, exception classification, resource profile, standard, large, 8 GiB, 32 GiB, 70 percent available RAM, 90 percent force memory, disk headroom
  link: [Open section](codebase.md#runtime-contracts-v2)

- id: secure-retrieval-and-xml
  title: Secure retrieval and XML boundaries
  anchor: secure-retrieval-and-xml
  purpose: Defines provider-host/public-address policy, redirects, byte quotas, cache integrity, safe multi-member archives, and non-resolving external-DTD handling.
  keywords: retrieval, SSRF, redirect, private IP, SHA-256, cache lock, capacity reservation, one cache scan, disk preflight, last_used_at, retention report, dry run, active path, minimum retained, quarantine, recovery, NCBI range fallback, Content-Range, compressed response, XML, archive, auxiliary member, traversal, DTD, SYSTEM, PUBLIC, entity
  link: [Open section](codebase.md#secure-retrieval-and-xml)

- id: msc6-source-services
  title: Source services
  anchor: msc6-source-services
  purpose: Explain source services and its implementation boundaries.
  keywords: source services
  link: [Open section](codebase.md#msc6-source-services)

- id: msc6-service-architecture
  title: Service integration and migration
  anchor: msc6-service-architecture
  purpose: Explain service integration and migration and its implementation boundaries.
  keywords: service integration, migration
  link: [Open section](codebase.md#msc6-service-architecture)

- id: converter-test-contracts
  title: Converter end-to-end test contracts
  anchor: converter-test-contracts
  purpose: Explain converter end-to-end test contracts and its implementation boundaries.
  keywords: converter end-to-end test contracts
  link: [Open section](codebase.md#converter-test-contracts)

- id: scoped-library-chemistry
  title: Scoped library chemistry
  anchor: scoped-library-chemistry
  purpose: Explain scoped library chemistry and its implementation boundaries.
  keywords: scoped library chemistry, sci-RNA-seq, empty control, bulk control, plate, C1, incompatible preparation
  link: [Open section](codebase.md#scoped-library-chemistry)

- id: sample-library-routing
  title: Sample and library technology routing
  anchor: sample-library-routing
  purpose: Explains shared GEO/native affirmative assay detection, Dropseq/10x identity and exclusions, plate evidence, bulk suspensions, exact channel chemistry precedence, mixed routing and complete output regressions.
  keywords: GEO array categories, spotted DNA/cDNA, GSE100, preset preservation, SC3Pv2, singlecell_type, GSM5388031, GSM9254695, Visium, scRNA, TechnologyDecision, protocol registry, mixed libraries
  link: [Open section](codebase.md#sample-library-routing)

- id: miniml-v3-only-cutover
  title: MINiML compatibility and migration
  anchor: miniml-v3-only-cutover
  purpose: Regenerate saved v2 inputs and distinguish explicit legacy import from canonical decoding.
  keywords: MSC 8, v3 only, v2 rejection, migration, saved input, checkpoint separation
  link: [Open section](codebase.md#miniml-v3-only-cutover)

- id: native-archive-imports
  title: Native archive converters, metadata and enrichment
  anchor: native-archive-imports
  purpose: Native SRA/ENA discovery, parsing, preservation and conversion contracts; accepted-workflow library facts, shared-run consensus, missing authored cells, coupled layout geometry, repeated secondary accession/source rows and legacy positional import.
  keywords: sra2json, ena2json, SRASource, ENASource, SRAParser, ENAParser, extensions.insdc, native identity, custom factor names, explicit protocols, BioSample Owner, EntrezRecords, ENA linked NCBI contacts, Contacts, contact_ref, secondary_email, JSON cross-references, ELink, DOI verification, PMCID, numeric PMID normalization, versionless assembly cross-references, scoped publications, PubMed hydration, publication-only enrichment, publication status, final IDF comment order, protocol deduplication, P-MTAB, protocol block, unused protocols, native FASTQ rows, checksum verified mirrors, FASTQ_ALTERNATIVE_URI, file aliases, repeated processed relationships, SRF, SUBMITTED_FILE, ARCHIVE_FILE, index reads, archive alternatives, ArrayExpress accession comments, NONE file placeholders, spaced ENA dates, administrative sample status, complete_native_paths, channel molecule, study supplementary file, result-scoped processing, INSDC center, organization relationships, BioSample access, no-enrich cleanup, native date precision, scoped protocol enrichment, ordered processing branches, conflicting run identifiers, paired file aliases, peer-only runs, enrichment precedence, verified E-GEOD lookup, CLI reports
  link: [Open section](codebase.md#native-archive-imports)

- id: native-archive-contract
  title: Archive extension and field mappings
  anchor: native-archive-contract
  purpose: Documents residual extension and field mappings, occurrence-scoped administrative projections, verified Sample Name, local Alias namespace, full unit groups, opaque reference targets, verified organization identity, platform families and native protocol-method recovery.
  keywords: extensions.insdc, residual v2, scoped date residuals, ordered path residuals, occurrence skeletons, Projection, study descriptions, archive-date attributes, source occurrences, multiplicity, private evidence, files, pool, host, dates, statistics, analysis, assembly, library_description, prepare_native_protocols, method sentences, library preparation, enzyme motifs, protocol hardware, saved JSON method recovery, local_platforms, coalesce_organizations, repository_databases, source_occurrences, vocabulary declarations, persisted declaration conflicts, peer vocabulary namespaces, partial workflow coverage, organization identity exclusion, E-GEOD probe validation, direct publications, literature cross-reference, PMID residual identity
  link: [Open section](codebase.md#native-archive-contract)

- id: native-archive-fidelity
  title: Native retrieval and enrichment fidelity
  anchor: native-archive-fidelity
  purpose: Identity validation, structured workflow merging and file URI export contracts; structured checksums, CRAM/CRAI diagnostics, catalogue-backed locations, literal filename hashes, unbound unit companions, scoped plate preparation and person identity before display deduplication.
  keywords: exact coupled organism occurrence, original read inventories, strict subset, sparse file ambiguity, compatibility components, aliased workflow residuals, inverse source projection, verified companion bundle, occurrence ambiguity, compound method application, exact BioSamples attribute fallback, opaque file origins, companion_files, result_layout, MEX, Cell Ranger, MATRIX_BARCODES, MATRIX_FEATURES, assembly supporting documents, primary read sets, explicit mate index lane coverage, file repository, source_accession, SAMPLE_FILE, source-scoped results, scoped IDF people, inline sample contacts, exact person facts, ambiguous protocol definitions, registered protocol identity, protocol type aliases, PRJA, BioProject UID, BioSample UID, Accession search, PRJDA, assembly version, File URI, qualified units, contributor, organization, platform, person roles, scoped dates, associated analysis, indexed file locations, structured addresses, assembly reports, padded protocol slots, unnamed protocol definitions, sparse file paths, complete result branches, native SDRF topological ordering, protocol column anchors, filename-only result coverage, checksum aliases, repeated vocabulary versions, additive scoped contact references, native assay evidence, blank ontology identifiers, submitted filename scan aliases, residual channel siblings, bounded SequenceDataURI ranges, authored method projection coverage, BioSD_SAMPLE accession projection, database, sample_ref, indexed_statistics, harmonization decoding
  link: [Open section](codebase.md#native-archive-fidelity)

- id: native-archive-workflows
  title: Native provider workflows, explicit study/project aliases, identity recovery and processing indexes
  anchor: native-archive-workflows
  purpose: Documents native workflows and stage timings, immutable construction checkpoints, scoped relationship and residual-occurrence indexes, candidate sharing, the retained inventory contracts, safe failure accounting and bounded ENA/BioSamples overlap with deterministic merging, cancellation and shared byte budgets.
  keywords: sample alias index, experiment inventory index, workflow binding, original platform associations, linear normalization, native_failure, NativeProviderFailure, missing-record recovery, batch split, eight attempts, membership_complete, fallback_samples, record_coverage, SRASource, ENASource, History, Portal, Browser, umbrella, sample expansion, network_workers, two lanes, cancellation, aggregate bytes
  link: [Open section](codebase.md#native-archive-workflows)

- id: sra-publication-concurrency
  title: Bounded SRA publication-link concurrency
  anchor: sra-publication-concurrency
  purpose: Explains two-worker ELink retrieval, ordered source-bound citation merging, serial compatibility, cancellation, shared limits and stage timings.
  keywords: SRASource, ELink, publication_links, network_workers, 100 UIDs, publication ownership, cache lock, publication_link_retrieval, publication_owner_resolution, publication_link_merge, golden outputs
  link: [Open section](codebase.md#sra-publication-concurrency)

- id: native-archive-cli
  title: Native command flags and outcomes
  anchor: native-archive-cli
  purpose: Documents native command flags and outcomes.
  keywords: sra2json, ena2json, include-peer, enrich-from-geo-ae, evidence, accession-resolution evidence, report, overwrite
  link: [Open section](codebase.md#native-archive-cli)

- id: native-archive-api
  title: Native Python interfaces
  anchor: native-archive-api
  purpose: Documents native python interfaces.
  keywords: ArchiveImportResult, StudyImportOutcome, SRA2JSONConverter, ENA2JSONConverter, pure parser
  link: [Open section](codebase.md#native-archive-api)

- id: native-archive-validation
  title: Native import tests
  anchor: native-archive-validation
  purpose: Documents native import tests.
  keywords: TDD, offline, live_api, accession joins, downstream exports, saved run refresh, citation preservation, identifier-bound publication merge, transitive citation conflicts, publication occurrence counts, partial retrieval, BioSample owner roles, linked ontology completion, compatible enrichment annotations, biological node scope, compound method normalization, explicit experiment factors, legacy ontology URI
  link: [Open section](codebase.md#native-archive-validation)

## Stable aliases and supporting documents

- [H5AD metadata schema](codebase.md#h5ad-metadata-schema-v1): historical anchor retained; current metadata schema is 2.0.
- [Source services](codebase.md#msc6-source-services) and [service integration](codebase.md#msc6-service-architecture): older release anchors remain valid for the current architecture.
- [Rootless acceptance, 2026-07-31](rootless-acceptance-2026-07-31.md): historical live-run evidence, separate from current offline verification.
- [Source fixture catalogue](../tests/fixtures/README.md) and [test audit](../tests/AUDIT.md): fixture provenance and coverage decisions.
- [INSDC reference material](codebase.md#insdc-provider-reference-material): vendored provider specifications; this is not an installed SRA/ENA converter interface.

## Retrieve a section

From the repository root, print a section and its subsections by anchor:

```bash
python3 - architecture oop-design <<'PYCODE'
import pathlib, re, sys
text = pathlib.Path("docs/codebase.md").read_text()
for anchor in sys.argv[1:]:
    start = text.index(f'<a id="{anchor}"></a>')
    heading = re.search(r"^(#{2,6}) .+$", text[start:], re.M)
    level = len(heading.group(1))
    rest_start = start + heading.end()
    end = re.search(r"^#{1," + str(level) + r"} ", text[rest_start:], re.M)
    print(text[start:rest_start + end.start() if end else None].rstrip())
PYCODE
```

Preserve stable anchors when reorganizing material. Update this index and the
canonical guide together when an interface, workflow, or contract changes.

- id: fidelity-contracts
  title: Scientific fidelity and archive validation
  anchor: fidelity-contracts
  purpose: Strict preparation rollback, typed array qualifiers, provider dates, biological aliases and detailed library modality.
  keywords: strict, invalid_candidate, ERP000263, ERP185509, term source, array assay, OrganismPart, modality_detail, nuclei extraction, bound modality conflicts, Visium, GeoMx
  link: [Open section](codebase.md#fidelity-contracts)

- id: scientific-source-selection
  title: Scientific source selection and fidelity
  anchor: fidelity-contracts
  purpose: Repository precedence, portable conflict/text evidence, reproducible library-conflict order, optional per-input metadata budgets, protocol qualifiers, file-branch scope and immutable projection/merge costs.
  keywords: standard, curators, native, source_conflict, MSCConflict, portable conflicts, source_selection, MSCTextNormalization, source encoding, reversible decoding, AE source alias, peer sample aliases, covered acquisition prefixes, branch annotation scope, file alternatives, row multiplicity, bound recorded paths, protocol qualifiers, tissue, GeoMx, performance, immutable children
  link: [Scientific contracts](codebase.md#fidelity-contracts); [Curator enrichment presets](curators-reference.md#enrichment-presets)

- id: recorded-provider-audit
  title: Recorded provider audit
  anchor: recorded-provider-audit
  purpose: Tracked full-panel roster with external hashed evidence, source conversion versus saved-package projection, offline isolation and independent deposited-source ownership checks.
  keywords: audit_recorded_provider, panel, 18 studies, 74 routes, 222 calls, manifest, evidence-root, artifacts-dir, replay, fixture miss, expected failure, parser-merge, native HTTP, repeated headers, row multiplicity, source hashes, comment ownership, terminal factors
  link: [Open section](codebase.md#recorded-provider-audit)

- id: metadata-integrity
  title: Canonical workflows, file identity and semantic integrity
  anchor: metadata-integrity
  purpose: Shared network-free typed workflow preparation, channel identity, file provenance and role resolution, semantic errors versus scientific review, sealed candidate replay.
  keywords: prepare_workflows, AssayPath, ProtocolApplication, channel occurrence, msc_sample, blank owner, CEL, FASTQ, checksums, submitted files, unpaired reads, taxonomy, qualifier ownership, biological units, candidate replay, reviewed derivatives, legacy transformations, audit_integrity_acceptance, audit_integrity_scientific, audit_integrity_legacy, audit_integrity_timing, metadata-integrity-validation
  link: [Open section](codebase.md#metadata-integrity)

- id: live-integrity-followup
  title: New live conversions and runtime review
  anchor: live-integrity-followup
  purpose: Bounded fresh three-study acquisition, controlled 45-cell offline replay, scientific review, complete metadata inventory and separate runtime/fidelity evidence without production changes.
  keywords: audit_live_integrity, audit_live_integrity_review, GSE11817, GSE26884, GSE37703, SRP012607, 2368e51, MSC-LIVE-001, MSC-LIVE-002, MSC-LIVE-003, experiment relations, feature_extraction, taxid, sparse protocol columns, source conflicts, live runtimes, CPU, peak RSS, response reuse, 300 seconds, 200 requests
  link: [Open section](codebase.md#live-integrity-followup)

- id: authorship-curated-audit
  title: Publication authors and complete curated metadata audit
  anchor: authorship-curated-audit
  purpose: Frozen source/reference audit and repaired author, characteristic, relationship and contact preservation with sealed candidate replay and independent full IDF/SDRF checks.
  keywords: audit_authorship, 942ef67, authors, initials, suffix, consortium, Unicode, RelatedExperiment, untagged characteristics, source preservation, curator-only, reference-assisted, 18 studies, E-MTAB-6486, GSE328265, DRP000001, runxfail, candidate-revision, candidate-review, sealed bundle, contact consolidation, BioSample owner organization, ambiguous contact, structured address, persistent identifiers, 19 studies, DOI derivative, curator review, audit_additional_conversions, GSE13398, GSE31356, GSE52778, SRP033351, ERP148790, ERP185509, five-study follow-up, MSC-EXTRA-001, blank characteristic comments, audit_additional_review, FASTQ run ownership, opaque response hashes, reference-only factors, acquisition ceilings
  link: [Open section](codebase.md#authorship-curated-audit)

- [Depth-aware harmonization and review transport](codebase.md#harmonization-depth-contract): MINiML 3.1, patch 3.2, Atlas 1.1 review policy, verified source-pointer maps, MINiMLPatchApplication, legacy fingerprints, ancestor names, collision groups, exact compatibility fixtures.

- [MSC 9 fidelity and performance review](codebase.md#msc9-validation): constructor retrieval regression, reviewed golden differences, three paired offline runs, timing, memory and validation scope.

- [Atlas 1.2 evidence compatibility](codebase.md#atlas12-evidence): independent statuses, nullable failed reviews, full assessments, occurrence provenance, legacy reads.

- [Bounded connection-pool acquisition](codebase.md#bounded-pool-acquisition): cancellation, deadlines, connection timeout, slot cleanup and unchanged retry ownership.

- [Harmonized serialization cost](codebase.md#harmonized-serialization-cost): measured companion scans, unchanged values, grouping and deterministic complexity regression.

- id: sample-selection-and-fidelity
  title: Sample selection and supplied-source fidelity
  anchor: sample-selection-and-fidelity
  purpose: Pure experiment-preserving selection, versioned analysis/context roles, scalar provenance and repaired source experiment/protocol/taxonomy projection.
  keywords: MINiMLSampleSelection, select_miniml_samples, sample_role, selection_content_fingerprint, msc_sample_selection, context, closure, taxid, feature_extraction, MSC-LIVE-001, MSC-LIVE-002, MSC-LIVE-003
  link: [Open section](codebase.md#sample-selection-and-fidelity)

- [GEO failure identity and scoped preparation recovery](codebase.md#geo-failure-identity-and-scoped-preparation-recovery) covers collection evidence states, missing citation fields, run inventory gaps, exact PubMed article recovery and same-sample curation. It also describes experiment and project batching and cache revalidation.
