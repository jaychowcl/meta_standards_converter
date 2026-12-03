<!--
Authors

Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
https://github.com/jaychowcl
https://saezlab.org
https://www.ebi.ac.uk/about/teams/functional-genomics/
-->
# MSC production UI specification

The public UI submits metadata conversions to one MSC service. A visitor can convert public study identifiers, previously saved studies, uploaded metadata or approved provider URLs, inspect each study's result and download its files. The frontend team owns presentation and deployment. The backend returns versioned JSON and privately scoped downloads. Use the running service's `GET /openapi.json` for transport types and `GET /v1/capabilities` for the image revision, available controls and configured limits.

<a id="submission"></a>
## Submission screen

Use a single form with **Sources**, **Output**, **Preparation** and a collapsed **Advanced** section. Require one output per job. Offer MAGE-TAB as the initial UI selection. Keep all per-input controls attached to the input's stable `id`. An upload's client-visible relative filename is its reference in the request. Use upload filenames or opaque accessions in the form. Render all study values and diagnostics as text.

| Control | Request field, values and default | When shown and how to validate |
| --- | --- | --- |
| Add accessions or URL | `inputs[].sources`, nonempty array. Assign a unique `inputs[].id`. | Always. Split pasted accessions into separate logical inputs. Accept GEO Series, ArrayExpress/BioStudies and recognised INSDC IDs. Use HTTPS for provider URLs. Show the approved suffixes from capabilities. |
| Upload metadata | Multipart `files`, referenced by `inputs[].sources`. | GEO family XML/archive, SRA/ENA XML, MSC MINiML JSON, Atlas or Curator envelopes, or MAGE-TAB. Allow an adjacent matching `.msc-receipt` for saved JSON. Show each filename and size. A generic sample CSV is an output. |
| Source reader | `in_type` or `inputs[].in_type`; automatic initially, other choices from capabilities. | Advanced. Offer an explicit reader for ambiguous sources. For a directory use its uploaded relative name, or `.` for the upload root. |
| Pair IDF and SDRFs | For an IDF source use `in_type: "magetab"` and `companions.sdrf` with one or more filenames. For an SDRF source use `companions.idf` for its IDF. | MAGE-TAB files. Show separate IDF and SDRF pickers, preserve original filenames, and identify the missing companion by name. Explicit SDRF selections can also use `input_options.sdrf_sources`. |
| Output | `out_type`: `magetab`, `json`, `tsv`, `csv`. Required by the API. | Always. Label the choices “MAGE-TAB (IDF and SDRF)”, “MSC study JSON”, “Sample table (TSV)”, and “Sample table (CSV)”. |
| Enrichment | `preparation.enrichment`: `standard` (default), `curators`, `off`. | Always. Standard checks available linked records. Curators preserves populated primary-source fields during native/publication preparation. Off uses supplied evidence without supplementary enrichment. |
| Related studies | `preparation.expand_studies`, default true. | Always, including when enrichment is off. For self-contained file conversion select off and disable expansion. A public accession still requires retrieval. |
| Supplementary sources | `preparation.linked_metadata` and `preparation.peer_provider`, default true. | Advanced, standard enrichment only. Label them “Look up linked GEO/ArrayExpress metadata” and “Consult the peer archive”. |
| INSDC reader preference | `insdc_default`: `ena` (default) or `sra`. | Advanced for INSDC IDs without a native routing preference, including DDBJ. An explicit reader overrides automatic routing. |
| Remove empty GEO fields | `inputs[].input_options.remove_empty`, default true. | GEO accession, XML, or family archive. |
| Retain archive evidence | `inputs[].include_evidence`, default false. | SRA/ENA accession readers, including DDBJ via ENA. MSC supplies job-local provider response files in downloads when evidence is available. |
| MAGE-TAB presentation | `output_options.magetab_view`: `detailed` (default) or `curator`. | MAGE-TAB only. The curator view simplifies eligible sample/file columns. Both views contain IDF and SDRF. This control is independent of the enrichment preset. |
| Platform | `output_options.platform_handler`; omit for automatic, or select an advertised handler. | Advanced, MAGE-TAB only. Populate from capabilities, which include array, bulk, single-cell and spatial layouts. |
| Aggregate dataset groups | `output_options.aggregate`, default false. | JSON, CSV and TSV only. Combines datasets **within one logical input**. Independent batch inputs keep their own results. |
| Replacement profile | `replacement_profile_file` is an uploaded JSON filename, or `output_options.replacement_profile` is the object. Omit by default. | Advanced, MAGE-TAB/CSV/TSV. Validate schema `1.0` and supported replacements. A profile changes the export projection. Use one entry method. |
| Allow a table with projection errors | `output_options.allow_invalid`, default false. | Advanced, CSV/TSV only. Preserve the validation result alongside the download. Structural input errors still stop conversion. |
| Batch manifest and overrides | `input_manifest` is an uploaded v2.0 JSON file. Per-input `preparation`, `input_options`, `output_options` belong to each row. | Advanced. Show manifest errors before retrying submission. Sources are arrays even for one file. A per-input preparation object replaces the whole preparation policy and fills its own defaults. |
| Batch failure and folder handling | `fail_fast` and `recursive`, both default false. | Batch or directory inputs. Label them “Stop after the first unsuccessful input” and “Include subfolders”. Show the configured input, file and byte ceilings before uploading. |

Disable inapplicable settings and omit them from the payload. The backend validates the submitted settings independently. A `422` can identify an unknown field, invalid replacement, missing upload, duplicate input ID or incompatible option. A file recognised only after conversion starts can produce a failed input in an accepted job. Keep the form values available after a rejected submission.

| Validation location | Suggested inline message and resulting UI state |
| --- | --- |
| Sources, upload or URL | “Enter a supported accession, choose an approved HTTPS provider URL, or attach the named file.” Keep the affected source editable. Show the actual byte/file ceiling on an oversized upload. |
| Reader, INSDC preference, or per-reader options | “Choose an available reader and options supported by that reader.” Highlight the input row. Offer ENA or SRA for the default INSDC reader. |
| IDF / SDRF selection | “Attach the SDRF named in this IDF, or select the intended companion.” List the affected filename and choices. A conversion-time missing or ambiguous match stays visible as a failed input. |
| Output, view, or platform | “Select an output and a supported view or handler.” Refresh choices from capabilities and associate the error with the affected output or override. |
| Enrichment and switches | “Choose standard, curators or off.” Use checkbox or switch values for related studies, peer lookup, linked lookup, removing empty fields, and retaining evidence. Restore a valid boolean if an imported manifest supplies a different type. |
| Aggregation, table validation or replacement profile | “This option does not apply to the selected output.” For an invalid profile, identify the failing replacement and let the user replace the upload. Keep successful exports with projection errors visible with their actual validation status. |
| Manifest, row IDs, folder or failure handling | “Use a version 2.0 manifest with unique IDs and a nonempty list of sources for each input.” Highlight the row or property in the API error. Recursive discovery and stop-on-first-failure take booleans. A skipped input gets its own result row. |

<a id="transport"></a>
## Submit and monitor

1. Send `POST /v1/jobs` with `application/json` for accessions or URLs. For uploads send `multipart/form-data` with one text field called `request` containing the JSON description and one repeated `files` part per file. The workflows guide includes executable requests.
2. Expect `202` with `id`, `access_token` and `status_url`. Send `Authorization: Bearer <access_token>` on every subsequent job request. Retain the token privately for the job tab. Avoid logging it or putting it in a query string. Use a same-origin reverse proxy or a deployment-owned frontend backend for cross-origin integration.
3. Poll `GET /v1/jobs/{id}` approximately every two seconds while `state` is `queued` or `running`. Show the stage, current item ID, finished/total counts, and the outcome rows in `items` as individual inputs finish. Artifact links become available after the job commits its report and downloads. Use indeterminate progress before discovery provides a total. Preserve the job location across page refresh if the product supports private session storage.
4. Stop polling at `finished`, `failed`, `interrupted` or `timed_out`. A finished worker can return a complete, partial or failed **conversion**. An operational failure can carry an `error` with an action. Show the reported expiry as a local date and time. On `404`, explain that the job link, access token or retention period may no longer be valid.
5. Use `413` for submission size, `415` for encoding, `422` for invalid fields and `429` for capacity. Honour `Retry-After` on capacity responses. A download requested before results are ready returns `409`.

<a id="results"></a>
## Results and downloads

Show one row per input. Include the requested study, resolved provider/dataset IDs, execution, completeness, validation, and publication/review disposition. Open the per-job report for detailed findings. Group them by input, dataset, affected field and severity. Offer the source/provider, HTTP status, suggested action, sample or run, and package index or JSON location when present. Advisory findings can accompany a complete result.

| Download | Endpoint and UI behavior |
| --- | --- |
| Published files | `GET /v1/jobs/{id}/artifacts/{artifact_id}`. Use the artifact IDs returned by the service. Display name and byte size. Group IDF with SDRF and JSON with its receipt. Use the bearer header when fetching the bytes. |
| Conversion report | `GET /v1/jobs/{id}/report`. Show findings in the UI and offer the original report JSON for download. Per-item `artifacts` maps filenames to opaque IDs. |
| Download all | `GET /v1/jobs/{id}/download`. ZIP contains `report.json` and the committed files under `files/`, including any requested archive evidence. Keep available files accessible on partial and mixed jobs. |

These abbreviated response examples show the fields used to select a result presentation. The full job response also includes private-job metadata, progress, expiry, artifact descriptors and any operational error.

| Case | Representative status response fields | Presentation |
| --- | --- | --- |
| Complete | `{"state":"finished","status":"complete","items":[{"id":"study","execution":"succeeded","completeness":"complete","validation":"valid","publication":"not_requested"}]}` | Show files and advisory findings. |
| Valid partial | `{"state":"finished","status":"partial","items":[{"id":"archive","provider":"ena","execution":"succeeded","completeness":"partial","validation":"valid","publication":"review_required"}]}` | For E-MTAB-16245 the recorded run used ENA after BioStudies returned 403 for the original deposit. Name both sources, identify the unavailable original annotations, and enable both generated MAGE-TAB downloads. |
| Failed input | `{"state":"finished","status":"failed","items":[{"id":"upload","status":"failed","execution":"failed","artifacts":{}}]}` | Show the failed stage and actionable finding, for example a missing SDRF. Offer the report. |
| Mixed batch | `{"state":"finished","status":"partial","items":[{"id":"first","status":"complete"},{"id":"second","status":"failed"},{"id":"third","status":"skipped"}]}` | Show the successful download, reason for failure, and why the remaining input was skipped. |

[Production workflows and CLI crosswalk](production-workflows.md) · [Curator findings and archive recovery](curators-reference.md#curation-warnings)
