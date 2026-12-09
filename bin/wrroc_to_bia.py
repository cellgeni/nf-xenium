#!/usr/bin/env python3
"""Convert an nf-xenium Workflow Run RO-Crate into a BioImage Archive submission.

nf-prov writes a Workflow Run RO-Crate (WRROC) at the end of a successful run. It
records the workflow, the tasks, the parameters and every published output. The
BioImage Archive (BIA) expects a different RO-Crate: a bia:Study whose datasets
are described with REMBI/MIFA metadata, plus a file_list.tsv that lists every file
(profile ``bia-submission-v0`` of
https://github.com/BioImage-Archive/bia-ro-crate-validator).

This script reads the WRROC and the published outputs, sorts the files into BIA
datasets, and writes a new submission folder:

    <out>/ro-crate-metadata.json   BIA study, datasets, protocols, annotation methods
    <out>/file_list.tsv            one row per file
    <out>/<files>                  links (or copies) of the listed files

Datasets:
  #xenium-images          morphology.ome.tif and morphology_focus/*.ome.tif from the
                          bundles (deduplicated across methods of the same sample)
  #he-images              registered H&E images (registration/palom/)
  #segmentation-<method>  segmentation polygons/masks and the segmentation files of
                          each re-imported bundle, linked to their source images
  #workflow-provenance    the WRROC itself plus the nf-prov/trace/report files
  #derived-data           everything else (transcripts, matrices, QC, downstream);
                          only with --include-other

Study-level facts the run cannot know (title, authors, biosample...) come from a
YAML file; see assets/bia/bia_metadata_template.yaml.

Example:
    bin/wrroc_to_bia.py results/ro-crate-metadata.json -m bia_metadata.yaml \\
        -o results_bia
    bia-ro-crate validate results_bia --profile bia-submission-v0
"""

from __future__ import annotations

import argparse
import datetime as dt
import fnmatch
import json
import os
import re
import shutil
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_CONTEXT = SCRIPT_DIR.parent / "assets" / "bia" / "bia_ro_crate_context.jsonld"

BIA = "http://bia/"
T_IMAGE = BIA + "Image"
T_ANNOTATION = BIA + "AnnotationData"
T_FILE = BIA + "File"

ALLOWED_LICENSES = {
    "https://creativecommons.org/publicdomain/zero/1.0/",
    "https://creativecommons.org/licenses/by/4.0/",
}
# File paths accepted by the BIA file-list parser.
VALID_PATH = re.compile(r"^[a-zA-Z0-9 !\-_.*'()/]+$")
INVALID_PATH_CHAR = re.compile(r"[^a-zA-Z0-9 !\-_.*'()/]")

TAXA = {
    "human": ("Homo sapiens", "human", 9606),
    "mouse": ("Mus musculus", "mouse", 10090),
}
FBBI_FLUORESCENCE = "http://purl.obolibrary.org/obo/FBbi_00000246"
FBBI_BRIGHTFIELD = "http://purl.obolibrary.org/obo/FBbi_00000243"

# Xenium multimodal cell segmentation stain channels, keyed by the morphology_focus file stem.
XENIUM_CHANNELS = {
    "dapi": ("DAPI", "Nuclear DNA"),
    "atp1a1_cd45_e-cadherin": ("ATP1A1 / CD45 / E-Cadherin", "Cell boundaries"),
    "18s": ("18S rRNA", "Cell interior (RNA)"),
    "alphasma_vimentin": ("alphaSMA / Vimentin", "Cell interior (protein)"),
}

BUNDLE_IMAGE = re.compile(r"^(morphology(_mip)?\.ome\.tiff?|morphology_focus/[^/]+\.ome\.tiff?)$")
# Files of a Xenium bundle that carry the segmentation itself.
BUNDLE_SEGMENTATION = {
    "cells.zarr.zip",
    "cell_boundaries.parquet",
    "cell_boundaries.csv.gz",
    "nucleus_boundaries.parquet",
    "nucleus_boundaries.csv.gz",
    "cells.parquet",
    "cells.csv.gz",
    "cell_id_map.csv.gz",
}
MASK_SUFFIXES = (".tif", ".tiff", ".zarr.zip", ".npy", ".npz")
POLYGON_SUFFIXES = (".geojson", ".json", ".parquet", ".csv.gz", ".csv", ".shp")


def as_list(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def ref(id_):
    return {"@id": id_}


def slug(text):
    return re.sub(r"[^a-zA-Z0-9_-]+", "-", text).strip("-").lower() or "x"


def warn(msg):
    print(f"WARNING: {msg}", file=sys.stderr)


# ----------------------------------------------------------------------------------------
# Workflow Run RO-Crate
# ----------------------------------------------------------------------------------------


class Wrroc:
    """Read-only view of the nf-prov Workflow Run RO-Crate."""

    def __init__(self, path: Path):
        self.path = path
        self.dir = path.parent
        data = json.loads(path.read_text())
        self.graph = {e["@id"]: e for e in data.get("@graph", [])}
        self.root = self.graph.get("./", {})
        main_id = (self.root.get("mainEntity") or {}).get("@id")
        self.workflow = self.graph.get(main_id, {})
        self.run = self._find_run(main_id)

        # publish action: published path -> task output id
        self.published_from = {}
        # task output id -> task CreateAction
        self.produced_by = {}
        for e in self.graph.values():
            if "CreateAction" not in as_list(e.get("@type")):
                continue
            if e["@id"].startswith("#publish/"):
                obj = (e.get("object") or {}).get("@id")
                for r in as_list(e.get("result")):
                    self.published_from[r["@id"].rstrip("/")] = obj
            elif e["@id"].startswith("#task/"):
                for r in as_list(e.get("result")):
                    self.produced_by[r["@id"]] = e

    def _find_run(self, main_id):
        for m in as_list(self.root.get("mentions")):
            e = self.graph.get(m.get("@id"))
            if e and "CreateAction" in as_list(e.get("@type")):
                return e
        for e in self.graph.values():
            if "CreateAction" in as_list(e.get("@type")) and (e.get("instrument") or {}).get("@id") == main_id:
                return e
        return {}

    def get(self, ref_or_id):
        id_ = ref_or_id.get("@id") if isinstance(ref_or_id, dict) else ref_or_id
        return self.graph.get(id_)

    @property
    def params(self):
        out = {}
        for r in as_list(self.run.get("object")):
            e = self.get(r) or {}
            if "PropertyValue" in as_list(e.get("@type")) and e.get("name"):
                out[e["name"]] = e.get("value")
        return out

    def output_paths(self):
        """Relative paths of the files/directories the run published into the crate."""
        out = []
        for r in as_list(self.run.get("result")):
            e = self.get(r) or {}
            types = as_list(e.get("@type"))
            id_ = e.get("@id", "")
            if id_.startswith("#") or "://" in id_:
                continue
            if "File" in types or "Dataset" in types:
                out.append(id_.rstrip("/"))
        return out

    def workflow_files(self):
        """main.nf, nextflow.config, README... that nf-prov copied next to the crate."""
        outputs = set(self.output_paths())
        out = []
        for r in as_list(self.root.get("hasPart")):
            id_ = r.get("@id", "").rstrip("/")
            if id_ and not id_.startswith("#") and "://" not in id_ and id_ not in outputs:
                out.append(id_)
        return out

    def lineage(self, rel_path, depth=4):
        """Names of the modules/processes that produced a published path, nearest first."""
        parts = PurePosixPath(rel_path).parts
        task_output = None
        for i in range(len(parts), 0, -1):  # the file itself, or the published folder holding it
            task_output = self.published_from.get("/".join(parts[:i]))
            if task_output:
                break
        names, seen, frontier = [], set(), [task_output] if task_output else []
        for _ in range(depth):
            nxt = []
            for out_id in frontier:
                task = self.produced_by.get(out_id)
                if not task or task["@id"] in seen:
                    continue
                seen.add(task["@id"])
                module = self.get(task.get("instrument") or {}) or {}
                name = module.get("name") or task.get("name", "").split(" (")[0].split(":")[-1]
                if name and name not in names:
                    names.append(name)
                nxt.extend(r.get("@id") for r in as_list(task.get("object")))
            frontier = nxt
        return names


# ----------------------------------------------------------------------------------------
# Files
# ----------------------------------------------------------------------------------------


@dataclass
class Entry:
    src: Path  # absolute source path (may be a symlink)
    rel: str  # path relative to the data root
    size: int
    kind: str  # xenium_image | he_image | segmentation | provenance | derived
    sample: str | None = None
    method: str | None = None
    inner: str | None = None  # path inside a Xenium bundle
    dest: str = ""  # path inside the submission
    dataset: str = ""
    ftype: str = T_FILE
    label: str = ""
    source_image: str = ""
    biosample: str = ""


def walk(root: Path, rel: str, skip: set[Path]):
    """Yield (abs_path, rel_path) for every file under root/rel, following symlinks."""
    start = root / rel
    if start.is_file():
        yield start, rel
        return
    if not start.is_dir():
        warn(f"published output not found on disk, skipped: {start}")
        return
    for dirpath, dirnames, filenames in os.walk(start, followlinks=True):
        d = Path(dirpath)
        dirnames[:] = sorted(n for n in dirnames if (d / n).resolve() not in skip)
        for name in sorted(filenames):
            p = d / name
            yield p, p.relative_to(root).as_posix()


def classify(rel: str):
    """Return (kind, sample, method, inner) for a path relative to the data root."""
    parts = rel.split("/")
    if parts[0] == "bundles" and len(parts) >= 4:
        sample, method, inner = parts[1], parts[2], "/".join(parts[3:])
        if BUNDLE_IMAGE.match(inner):
            return "xenium_image", sample, method, inner
        if inner in BUNDLE_SEGMENTATION:
            return "segmentation", sample, method, inner
        return "derived", sample, method, inner
    if parts[0] == "segmentation" and len(parts) >= 4:
        return "segmentation", parts[2], parts[1], "/".join(parts[3:])
    if parts[0] == "segmentation" and len(parts) == 3:  # segmentation/<sample>/<file>
        return "segmentation", parts[1], "segmentation", parts[2]
    if parts[0] == "registration" and re.search(r"\.ome\.tiff?$", rel, re.I):
        return "he_image", None, None, None
    if parts[0] == "provenance":
        return "provenance", None, None, None
    return "derived", None, None, None


def sanitise(rel: str, taken: set[str]):
    clean = "/".join(INVALID_PATH_CHAR.sub("_", p) for p in rel.split("/"))
    if clean in taken:
        stem, dot, ext = clean.partition(".")
        i = 1
        while f"{stem}_{i}{dot}{ext}" in taken:
            i += 1
        clean = f"{stem}_{i}{dot}{ext}"
    taken.add(clean)
    return clean


def file_type(entry: Entry):
    if entry.kind in ("xenium_image", "he_image"):
        return T_IMAGE
    if entry.kind == "segmentation":
        return T_IMAGE if entry.rel.lower().endswith((".tif", ".tiff")) else T_ANNOTATION
    return T_FILE


# ----------------------------------------------------------------------------------------
# Metadata from the run
# ----------------------------------------------------------------------------------------


def read_experiments(entries):
    """experiment.xenium of every bundle, keyed by sample."""
    out = {}
    for e in entries:
        if e.inner == "experiment.xenium" and e.sample not in out:
            try:
                out[e.sample] = json.loads(e.src.read_text())
            except (OSError, ValueError) as exc:
                warn(f"could not read {e.rel}: {exc}")
    return out


def distinct(experiments, key):
    vals = []
    for exp in experiments.values():
        v = exp.get(key)
        if v not in (None, "", []) and str(v) not in vals:
            vals.append(str(v))
    return ", ".join(vals)


def xenium_defaults(experiments):
    panel = distinct(experiments, "panel_name")
    chemistry = distinct(experiments, "chemistry_version")
    preservation = distinct(experiments, "preservation_method").replace("_", " ")
    stain = distinct(experiments, "segmentation_stain")
    serials = distinct(experiments, "instrument_sn")
    inst_sw = distinct(experiments, "instrument_sw_version")
    onboard = distinct(experiments, "analysis_sw_version")
    pixel = distinct(experiments, "pixel_size")
    zstep = distinct(experiments, "z_step_size")

    prep = "Tissue sections prepared for 10x Genomics Xenium in situ gene expression"
    if preservation:
        prep = f"{preservation.capitalize()} tissue sections prepared for 10x Genomics Xenium in situ gene expression"
    if panel:
        prep += f" with the {panel}" + (f" (chemistry {chemistry})" if chemistry else "")
    prep += "."
    if stain:
        prep += f" Morphology stain: {stain}."

    instrument = "10x Genomics Xenium Analyzer"
    details = [f"serial number {serials}" if serials else "", f"instrument software {inst_sw}" if inst_sw else ""]
    details = [d for d in details if d]
    if details:
        instrument += f" ({'; '.join(details)})"

    acq = "In situ imaging on the 10x Genomics Xenium Analyzer: a DAPI Z-stack (morphology.ome.tif)"
    acq += " and focus-projected morphology channels (morphology_focus/)."
    if pixel:
        acq += f" Pixel size {pixel} um" + (f", Z step {zstep} um." if zstep else ".")
    if onboard:
        acq += f" Onboard analysis {onboard}."

    organism = None
    orgs = {str(x.get("panel_organism", "")).lower() for x in experiments.values()} - {""}
    if len(orgs) == 1 and next(iter(orgs)) in TAXA:
        sci, common, taxid = TAXA[next(iter(orgs))]
        organism = {"scientific_name": sci, "common_name": common, "ncbi_taxon": taxid}

    return {
        "prep": {"name": "Xenium tissue preparation", "description": prep},
        "acq": {
            "name": "Xenium in situ imaging",
            "description": acq,
            "instrument": instrument,
            "imaging_method_names": ["fluorescence microscopy"],
            "fbbi_ids": [FBBI_FLUORESCENCE],
        },
        "organism": organism,
    }


# ----------------------------------------------------------------------------------------
# Building the BIA crate
# ----------------------------------------------------------------------------------------


class Builder:
    def __init__(self, wrroc: Wrroc, meta: dict, placeholders: bool):
        self.wrroc = wrroc
        self.meta = meta or {}
        self.placeholders = placeholders
        self.missing = []
        self.graph = {}

    def need(self, value, what):
        if value not in (None, "", []):
            return value
        if self.placeholders:
            return f"TODO: {what}"
        self.missing.append(what)
        return None

    def add(self, entity):
        self.graph[entity["@id"]] = {k: v for k, v in entity.items() if v not in (None, [], "")}
        return ref(entity["@id"])

    # -- study-level ---------------------------------------------------------------------

    def contributors(self):
        people = self.meta.get("contributors") or []
        people = [p for p in people if p.get("name")]
        if not people:
            agent = self.wrroc.get(self.wrroc.run.get("agent") or {})
            if agent and agent.get("name"):
                org = self.wrroc.get(agent.get("affiliation") or {}) or {}
                aff = [{"name": org["name"], "ror": org["@id"]}] if org.get("name") else []
                orcid = agent["@id"] if "orcid.org" in agent["@id"] else None
                people = [{"name": agent["name"], "orcid": orcid, "email": agent.get("email"),
                           "roles": ["submitter"], "affiliations": aff}]
        if not people:
            self.need(None, "contributors (at least one, with a name)")
            if self.placeholders:
                people = [{"name": "TODO: contributor name", "roles": ["submitter"]}]
        refs = []
        for i, p in enumerate(people, 1):
            member = []
            for j, a in enumerate(p.get("affiliations") or [], 1):
                member.append(self.add({
                    "@id": a.get("ror") or f"#affiliation-{i}-{j}",
                    "@type": ["Organization", "bia:Affiliation"],
                    "name": a.get("name"),
                    "address": a.get("address"),
                    "website": a.get("website"),
                }))
            refs.append(self.add({
                "@id": p.get("orcid") or f"#contributor-{i}",
                "@type": ["Person", "bia:Contributor"],
                "name": p["name"],
                "email": p.get("email"),
                "address": p.get("address"),
                "website": p.get("website"),
                "role": as_list(p.get("roles")),
                "memberOf": member,
            }))
        return refs

    def publications(self):
        refs = []
        for i, p in enumerate(self.meta.get("publications") or [], 1):
            refs.append(self.add({
                "@id": f"#publication-{i}",
                "@type": "bia:Publication",
                "name": p.get("title"),
                "doi": p.get("doi"),
                "pubmedId": str(p["pubmed_id"]) if p.get("pubmed_id") else None,
                "authorNames": p.get("authors"),
                "yearPublished": p.get("year"),
            }))
        return refs

    def biosamples(self, samples, organism_default):
        """Create bia:BioSample entities; return {sample_id: biosample_id}, default id."""
        entries = self.meta.get("biosamples") or [{}]
        mapping, default = {}, None
        for i, b in enumerate(entries, 1):
            bid = f"#biosample-{slug(b['id'])}" if b.get("id") else f"#biosample-{i}"
            org = b.get("organism") or organism_default
            taxa = []
            if org:
                taxid = org.get("ncbi_taxon")
                taxa.append(self.add({
                    "@id": f"NCBI:txid{taxid}" if taxid else f"#taxon-{slug(org.get('scientific_name', 'x'))}",
                    "@type": "bia:Taxon",
                    "scientificName": org.get("scientific_name"),
                    "commonName": org.get("common_name"),
                }))
            else:
                self.need(None, f"biosamples[{i}].organism (could not derive it from experiment.xenium)")
            self.add({
                "@id": bid,
                "@type": "bia:BioSample",
                "name": self.need(b.get("name"), f"biosamples[{i}].name"),
                "description": self.need(b.get("description"), f"biosamples[{i}].description"),
                "organismClassification": taxa,
                "experimentalVariableDescription": as_list(b.get("experimental_variables")),
                "extrinsicVariableDescription": as_list(b.get("extrinsic_variables")),
                "intrinsicVariableDescription": as_list(b.get("intrinsic_variables")),
            })
            for s in as_list(b.get("samples")):
                mapping[str(s)] = bid
            if not b.get("samples"):
                default = default or bid
        if len(entries) == 1:
            default = default or next(iter(mapping.values()))
        unassigned = sorted(s for s in samples if s and s not in mapping)
        if unassigned and not default:
            raise SystemExit(f"ERROR: samples without a biosample (add them to biosamples[].samples): {unassigned}")
        for s in unassigned:
            mapping[s] = default
        return mapping, default

    def workflow_protocol(self):
        w, run = self.wrroc.workflow, self.wrroc.run
        name = w.get("name") or self.wrroc.root.get("name") or "nf-xenium"
        version = w.get("version") or w.get("softwareVersion") or ""
        bits = [f"Processed with the {name} Nextflow pipeline" + (f" version {version}" if version else "")]
        if w.get("codeRepository") or w.get("url"):
            bits.append(f"({w.get('codeRepository') or w['url']})")
        if w.get("runtimePlatform"):
            bits.append(f"on {w['runtimePlatform']}")
        if run.get("@id"):
            bits.append(f"in run {run['@id'].lstrip('#')}")
        if run.get("startTime"):
            bits.append(f"from {run['startTime']} to {run.get('endTime', '?')}")
        desc = " ".join(bits) + "."
        if run.get("description"):
            desc += f" {run['description']}."
        desc += " Full provenance is in provenance/nf-prov-ro-crate-metadata.json (Workflow Run RO-Crate)."
        return self.add({
            "@id": "#nf-xenium-workflow",
            "@type": "bia:Protocol",
            "name": f"{name} {version}".strip(),
            "description": desc,
        })

    # -- main ----------------------------------------------------------------------------

    def build(self, entries, ctx, image_label_of, experiments):
        m = self.meta
        study_meta = m.get("study") or {}
        samples = sorted({e.sample for e in entries if e.sample})
        xdef = xenium_defaults(experiments)

        datasets = []
        kinds = defaultdict(list)
        for e in entries:
            kinds[e.kind].append(e)

        # H&E images are named after the H&E file: look for a known sample id in the name
        known = set(samples) | {str(s) for s in as_list(self.wrroc.params.get("sample_id")) if s}
        for e in kinds["he_image"]:
            name = PurePosixPath(e.rel).name
            e.sample = next((s for s in sorted(known, key=len, reverse=True) if s in name), None)
        samples = sorted({e.sample for e in entries if e.sample})

        # biosamples are only needed for the image datasets
        bio_map, bio_default = {}, None
        if kinds["xenium_image"] or kinds["he_image"]:
            bio_map, bio_default = self.biosamples(samples, xdef["organism"])

        def bio_for(e):
            """Biosample of an image: by sample id, else by a file-name glob in biosamples[].samples."""
            if e.sample in bio_map:
                return bio_map[e.sample]
            name = PurePosixPath(e.rel).name
            for pattern, bid in bio_map.items():
                if fnmatch.fnmatch(name, pattern):
                    return bid
            return bio_default

        orphans = [e.rel for e in kinds["xenium_image"] + kinds["he_image"] if not bio_for(e)]
        if orphans:
            raise SystemExit("ERROR: cannot tell which biosample these images belong to; add their sample id "
                             "or a file-name glob to biosamples[].samples:\n  - " + "\n  - ".join(orphans))

        prep_over = (m.get("specimen_preparation") or {})
        acq_over = (m.get("image_acquisition") or {})

        if kinds["xenium_image"]:
            channels = self.signal_channels(kinds["xenium_image"])
            p = {**xdef["prep"], **(prep_over.get("xenium") or {})}
            prep = self.add({
                "@id": "#xenium-specimen-preparation",
                "@type": "bia:SpecimenImagingPreparationProtocol",
                "name": p.get("name"),
                "description": p.get("description"),
                "signalChannelInformation": channels,
            })
            a = {**xdef["acq"], **(acq_over.get("xenium") or {})}
            acq = self.add(self.acquisition("#xenium-image-acquisition", a, "xenium"))
            used = sorted({bio_for(e) for e in kinds["xenium_image"]} - {None})
            datasets.append(self.add({
                "@id": "#xenium-images",
                "@type": ["Dataset", "bia:Dataset"],
                "name": "Xenium morphology images",
                "description": "DAPI Z-stack (morphology.ome.tif) and morphology focus images "
                               "(morphology_focus/, one file per stain channel) from the Xenium output bundles.",
                "associatedBiologicalEntity": [ref(b) for b in used],
                "associatedSpecimenImagingPreparationProtocol": [prep],
                "associatedImageAcquisitionProtocol": [acq],
            }))
            for e in kinds["xenium_image"]:
                e.dataset = "#xenium-images"

        if kinds["he_image"]:
            he_channel = self.add({
                "@id": "#channel-he",
                "@type": "bia:SignalChannel",
                "channelContentDescription": "Haematoxylin and eosin",
                "channelBiologicalEntity": "Nuclei (haematoxylin) and cytoplasm/extracellular matrix (eosin)",
                "signalContrastMechanismDescription": "Absorption (bright-field)",
            })
            p = {"name": "H&E staining",
                 "description": "Haematoxylin and eosin staining of the tissue section for bright-field imaging. "
                                "The images were registered to the Xenium DAPI image with PALOM.",
                 **(prep_over.get("he") or {})}
            prep = self.add({
                "@id": "#he-specimen-preparation",
                "@type": "bia:SpecimenImagingPreparationProtocol",
                "name": p.get("name"),
                "description": p.get("description"),
                "signalChannelInformation": [he_channel],
            })
            a = {"name": "H&E bright-field imaging",
                 "description": "Bright-field whole-slide imaging of the H&E-stained section.",
                 "imaging_method_names": ["bright-field microscopy"],
                 "fbbi_ids": [FBBI_BRIGHTFIELD],
                 **(acq_over.get("he") or {})}
            acq = self.add(self.acquisition("#he-image-acquisition", a, "he"))
            used = sorted({bio_for(e) for e in kinds["he_image"]} - {None})
            datasets.append(self.add({
                "@id": "#he-images",
                "@type": ["Dataset", "bia:Dataset"],
                "name": "Registered H&E images",
                "description": "H&E images registered to the Xenium morphology image (registration/palom/).",
                "associatedBiologicalEntity": [ref(b) for b in used],
                "associatedSpecimenImagingPreparationProtocol": [prep],
                "associatedImageAcquisitionProtocol": [acq],
            }))
            for e in kinds["he_image"]:
                e.dataset = "#he-images"

        by_method = defaultdict(list)
        for e in kinds["segmentation"]:
            by_method[e.method].append(e)
        for method in sorted(by_method):
            files = by_method[method]
            method_ref = self.annotation_method(method, files)
            did = f"#segmentation-{slug(method)}"
            datasets.append(self.add({
                "@id": did,
                "@type": ["Dataset", "bia:Dataset"],
                "name": f"Segmentation: {method}",
                "description": f"Segmentation outputs of method '{method}' for samples "
                               f"{', '.join(sorted({f.sample for f in files if f.sample}))}.",
                "associatedAnnotationMethod": [method_ref],
            }))
            for e in files:
                e.dataset = did
                if e.sample:
                    e.source_image = image_label_of.get(e.sample, "")

        protocol = None
        for kind, did, name, desc in (
            ("provenance", "#workflow-provenance", "Workflow provenance",
             "Workflow Run RO-Crate written by nf-prov, the workflow definition and the Nextflow "
             "execution reports of the run that produced this submission."),
            ("derived", "#derived-data", "Derived data",
             "Other pipeline outputs: transcripts, expression matrices, QC and downstream analyses."),
        ):
            if not kinds[kind]:
                continue
            protocol = protocol or self.workflow_protocol()
            datasets.append(self.add({
                "@id": did,
                "@type": ["Dataset", "bia:Dataset"],
                "name": name,
                "description": desc,
                "associatedProtocol": [protocol],
            }))
            for e in kinds[kind]:
                e.dataset = did

        if not datasets:
            raise SystemExit("ERROR: no files to submit were found")

        # biosample column, only when the images map to more than one biosample
        multi_bio = len({bio_for(e)
                         for e in kinds["xenium_image"] + kinds["he_image"]}) > 1
        if multi_bio:
            for e in kinds["xenium_image"] + kinds["he_image"]:
                e.biosample = bio_for(e) or ""

        # study
        wr_license = self.wrroc.root.get("license")
        license_ = study_meta.get("license") or (wr_license.get("@id") if isinstance(wr_license, dict) else wr_license)
        if license_ and license_ not in ALLOWED_LICENSES:
            raise SystemExit(f"ERROR: license {license_} is not accepted by the BIA; use one of {sorted(ALLOWED_LICENSES)}")
        date_published = study_meta.get("date_published") or (self.wrroc.run.get("endTime") or "")[:10] \
            or dt.date.today().isoformat()

        file_list = self.file_list_entities(multi_bio, any(e.label for e in entries))
        authors = self.contributors()
        pubs = self.publications()
        study = {
            "@id": "./",
            "@type": ["Dataset", "bia:Study"],
            "name": self.need(study_meta.get("title"), "study.title"),
            "description": self.need(study_meta.get("description"), "study.description"),
            "accessionId": self.need(study_meta.get("accession_id"), "study.accession_id"),
            "license": self.need(license_, "study.license"),
            "datePublished": str(date_published),
            "keywords": as_list(study_meta.get("keywords")),
            "acknowledgement": study_meta.get("acknowledgement"),
            "fundingStatement": study_meta.get("funding_statement"),
            "author": authors,
            "relatedPublication": pubs,
            "hasPart": [file_list] + datasets,
        }
        if self.missing:
            raise SystemExit("ERROR: missing required metadata (set it in the --metadata YAML, or pass "
                             "--allow-placeholders to draft with TODO values):\n  - " + "\n  - ".join(self.missing))
        study = {k: v for k, v in study.items() if v not in (None, [], "")}

        graph = [
            {"@id": "ro-crate-metadata.json", "@type": "CreativeWork",
             "conformsTo": ref("https://w3id.org/ro/crate/1.1"), "about": ref("./")},
            study,
            *self.graph.values(),
        ]
        return {"@context": ctx["@context"], "@graph": graph}

    def acquisition(self, id_, a, key):
        return {
            "@id": id_,
            "@type": "bia:ImageAcquisitionProtocol",
            "name": a.get("name"),
            "description": a.get("description"),
            "imagingInstrumentDescription": self.need(a.get("instrument"), f"image_acquisition.{key}.instrument"),
            "imagingMethodName": as_list(a.get("imaging_method_names")),
            "fbbiId": as_list(a.get("fbbi_ids")),
        }

    def signal_channels(self, images):
        refs, seen = [], set()
        # focus files first: their names carry the channel identifier (ch0000_dapi...)
        for e in sorted(images, key=lambda x: not (x.inner or "").startswith("morphology_focus/")):
            name = PurePosixPath(e.inner or e.rel).name
            m = re.match(r"^(ch\d+)_(.+?)\.ome\.tiff?$", name)
            if m:
                ident, key = m.groups()
            elif name.startswith("morphology"):
                ident, key = None, "dapi"
            else:
                continue
            if key in seen:
                continue
            seen.add(key)
            content, entity = XENIUM_CHANNELS.get(key.lower(), (key, None))
            refs.append(self.add({
                "@id": f"#channel-{slug(key)}",
                "@type": "bia:SignalChannel",
                "identifier": ident,
                "channelContentDescription": content,
                "channelBiologicalEntity": entity,
                "signalContrastMechanismDescription": "Fluorescence",
            }))
        return refs

    def annotation_method(self, method, files):
        over = (self.meta.get("annotation_methods") or {}).get(method) or {}
        nuclei = method.startswith("nuclei_")
        base = method[len("nuclei_"):] if nuclei else method
        target = "Nuclei" if nuclei else "Cell"
        lineage = []
        for f in files:
            for n in self.wrroc.lineage(f.rel):
                if n not in lineage:
                    lineage.append(n)
        desc = f"{target} segmentation of the Xenium data with '{base}'"
        if base.endswith("_ta"):
            desc += " (imported into Xenium Ranger as a transcript assignment)"
        desc += ", produced by the nf-xenium pipeline. Includes the segmentation polygons/masks and, where " \
                "present, the segmentation files of the Xenium Ranger bundle re-imported with it."
        if lineage:
            desc += f" Pipeline steps that produced these files (from the Workflow Run RO-Crate): {', '.join(lineage)}."

        types = set()
        for f in files:
            low = f.rel.lower()
            if ".zarr/" in low:  # SpatialData store: labels are masks, shapes are polygons
                if "/labels/" in low:
                    types.add("segmentation_mask")
                if "/shapes/" in low:
                    types.add("geometrical_annotations")
                continue
            if low.endswith(MASK_SUFFIXES):
                types.add("segmentation_mask")
            if low.endswith(POLYGON_SUFFIXES) and "cell_id_map" not in low:
                types.add("geometrical_annotations")
        samples = sorted({f.sample for f in files if f.sample})
        return self.add({
            "@id": f"#annotation-method-{slug(method)}",
            "@type": "bia:AnnotationMethod",
            "name": over.get("name") or f"{target} segmentation ({method})",
            "description": over.get("description") or desc,
            "methodType": as_list(over.get("method_type")) or sorted(types) or ["segmentation_mask"],
            "annotationCriteria": over.get("criteria")
            or "Automated segmentation by the pipeline; no manual annotation.",
            "annotationCoverage": over.get("coverage")
            or f"All {target.lower()}s in the imaged region of each sample ({', '.join(samples)}).",
            "annotationSourceIndicator": over.get("source_indicator"),
        })

    def file_list_entities(self, biosample_column, label_column):
        cols = [
            ("file_path", BIA + "filePath"),
            ("size_in_bytes", BIA + "sizeInBytes"),
            ("dataset", "http://schema.org/isPartOf"),
            ("type", "http://www.w3.org/1999/02/22-rdf-syntax-ns#type"),
            ("source_image", BIA + "associatedSourceImage"),
        ]
        if label_column:
            cols.append(("label", "http://schema.org/name"))
        if biosample_column:
            cols.append(("biosample", BIA + "associatedBiologicalEntity"))
        self.columns = [c for c, _ in cols]
        col_refs = []
        for i, (name, url) in enumerate(cols):
            col_refs.append(self.add({"@id": f"_:col{i}", "@type": "csvw:Column",
                                      "columnName": name, "propertyUrl": url}))
        self.add({"@id": "_:ts0", "@type": "csvw:Schema", "column": col_refs})
        return self.add({"@id": "file_list.tsv", "@type": ["File", "bia:FileList", "csvw:Table"],
                         "tableSchema": ref("_:ts0")})


# ----------------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------------


def collect(wrroc: Wrroc, data_root: Path, out_dir: Path, args):
    skip = {out_dir.resolve()}
    excluded = list(args.exclude or [])
    outputs = wrroc.output_paths()
    if args.scan or not outputs:
        if not outputs:
            warn("the Workflow Run RO-Crate lists no published outputs inside its folder (was prov.directory "
                 "pointing at a subfolder of the output directory?); scanning the data root instead")
        outputs = sorted(p.name for p in data_root.iterdir()
                         if p.resolve() not in skip and p.name != "ro-crate-metadata.json")

    entries, seen = [], set()

    def add(src, rel, kind=None):
        if rel in seen or any(fnmatch.fnmatch(rel, pat) for pat in excluded):
            return
        seen.add(rel)
        k, sample, method, inner = classify(rel)
        try:
            size = src.stat().st_size
        except OSError as exc:
            warn(f"cannot stat {src}, skipped: {exc}")
            return
        entries.append(Entry(src=src, rel=rel, size=size, kind=kind or k,
                             sample=sample, method=method, inner=inner))

    # provenance first, so the output walk does not file it as derived data: the WRROC itself,
    # the workflow files nf-prov copied next to it (main.nf, nextflow.config, README.md) and provenance/
    add(wrroc.path, "provenance/nf-prov-ro-crate-metadata.json", "provenance")
    for rel in wrroc.workflow_files():
        if (wrroc.dir / rel).is_file() and wrroc.dir == data_root:
            add(wrroc.dir / rel, rel, "provenance")
    if (data_root / "provenance").is_dir():
        for src, r in walk(data_root, "provenance", skip):
            add(src, r, "provenance")

    for rel in outputs:
        for src, r in walk(data_root, rel, skip):
            add(src, r)
    return entries


def dedupe_images(entries):
    """Keep one copy of each bundle image per sample (they are identical across methods)."""
    kept, dropped, first = [], [], {}
    for e in sorted(entries, key=lambda x: x.rel):
        if e.kind == "xenium_image":
            key = (e.sample, e.inner, e.size)
            if key in first:
                dropped.append(e)
                continue
            first[key] = e
        kept.append(e)
    return kept, dropped


def assign(entries, include_other):
    """Set dest paths, file types and image labels; return {sample: source-image value}."""
    entries[:] = [e for e in entries if include_other or e.kind != "derived"]
    taken = set()
    for e in sorted(entries, key=lambda x: x.rel):
        e.dest = e.rel if VALID_PATH.match(e.rel) and e.rel not in taken else sanitise(e.rel, taken)
        taken.add(e.dest)
        if e.dest != e.rel:
            warn(f"renamed for the BIA file list: {e.rel!r} -> {e.dest!r}")
        e.ftype = file_type(e)

    # morphology_focus/ holds one file per channel of one image: they share a label
    focus_label, morphology_path = {}, {}
    for e in entries:
        if e.kind != "xenium_image":
            continue
        if e.inner.startswith("morphology_focus/"):
            e.label = str(PurePosixPath(e.dest).parent)
            focus_label.setdefault(e.sample, e.label)
        elif e.inner.startswith("morphology."):
            morphology_path.setdefault(e.sample, e.dest)
    source = {}
    for s in set(focus_label) | set(morphology_path):
        vals = [v for v in (focus_label.get(s), morphology_path.get(s)) if v]
        source[s] = vals[0] if len(vals) == 1 else "[" + ", ".join(vals) + "]"
    return source


def materialise(entries, out_dir: Path, mode: str):
    if mode == "none":
        return
    for e in entries:
        dst = out_dir / e.dest
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        real = e.src.resolve()
        if mode == "symlink":
            dst.symlink_to(real)
        elif mode == "hardlink":
            os.link(real, dst)
        else:
            shutil.copy2(real, dst)


def load_yaml(path):
    if not path:
        return {}
    text = Path(path).read_text()
    try:
        import yaml
    except ImportError:
        if path.endswith(".json"):
            return json.loads(text)
        raise SystemExit("ERROR: PyYAML is not installed; install it or pass the metadata as JSON")
    return yaml.safe_load(text) or {}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split("\n\n", 1)[1])
    ap.add_argument("wrroc", help="nf-prov ro-crate-metadata.json, or the folder that holds it")
    ap.add_argument("-m", "--metadata", help="study metadata YAML (see assets/bia/bia_metadata_template.yaml)")
    ap.add_argument("-o", "--out", required=True, help="submission folder to create")
    ap.add_argument("--data-root", help="folder the published outputs are relative to (default: the WRROC's folder)")
    ap.add_argument("--link", choices=["symlink", "hardlink", "copy", "none"], default="symlink",
                    help="how to place the listed files in --out (default: symlink to the resolved file; "
                         "'none' writes only the metadata and file list)")
    ap.add_argument("--include-other", action="store_true",
                    help="also submit transcripts, matrices, QC and downstream outputs (#derived-data)")
    ap.add_argument("--exclude", action="append", metavar="GLOB",
                    help="skip files whose data-root relative path matches GLOB (repeatable), "
                         "e.g. 'bundles/*/*/morphology.ome.tif'")
    ap.add_argument("--no-dedupe", action="store_true",
                    help="keep the identical morphology images of every bundle of a sample")
    ap.add_argument("--scan", action="store_true",
                    help="list everything under --data-root instead of the outputs the WRROC records")
    ap.add_argument("--allow-placeholders", action="store_true",
                    help="fill missing required metadata with 'TODO' values instead of failing")
    ap.add_argument("--context", default=str(DEFAULT_CONTEXT), help="BIA JSON-LD context file")
    ap.add_argument("--force", action="store_true", help="write into --out even if it is not empty")
    args = ap.parse_args(argv)

    wrroc_path = Path(args.wrroc)
    if wrroc_path.is_dir():
        wrroc_path = wrroc_path / "ro-crate-metadata.json"
    if not wrroc_path.is_file():
        raise SystemExit(f"ERROR: {wrroc_path} not found")
    wrroc = Wrroc(wrroc_path.resolve())
    if not wrroc.run:
        raise SystemExit(f"ERROR: {wrroc_path} does not look like an nf-prov Workflow Run RO-Crate")
    data_root = Path(args.data_root).resolve() if args.data_root else wrroc.dir
    out_dir = Path(args.out).resolve()
    if out_dir == data_root:
        raise SystemExit("ERROR: --out must not be the data root (it already holds the WRROC ro-crate-metadata.json)")
    if out_dir.exists() and any(out_dir.iterdir()) and not args.force:
        raise SystemExit(f"ERROR: {out_dir} is not empty (use --force to write into it)")

    meta = load_yaml(args.metadata)
    ctx = json.loads(Path(args.context).read_text())

    entries = collect(wrroc, data_root, out_dir, args)
    dropped = []
    if not args.no_dedupe:
        entries, dropped = dedupe_images(entries)
    experiments = read_experiments(entries)  # before assign() drops the derived files
    image_label_of = assign(entries, args.include_other)

    builder = Builder(wrroc, meta, args.allow_placeholders)
    crate = builder.build(entries, ctx, image_label_of, experiments)

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "ro-crate-metadata.json").write_text(json.dumps(crate, indent=2) + "\n")
    with open(out_dir / "file_list.tsv", "w", newline="") as fh:
        fh.write("\t".join(builder.columns) + "\n")
        for e in sorted(entries, key=lambda x: (x.dataset, x.dest)):
            row = {"file_path": e.dest, "size_in_bytes": str(e.size), "dataset": e.dataset, "type": e.ftype,
                   "source_image": e.source_image, "label": e.label, "biosample": e.biosample}
            fh.write("\t".join(row[c] for c in builder.columns) + "\n")
    materialise(entries, out_dir, args.link)

    counts = defaultdict(lambda: [0, 0])
    for e in entries:
        counts[e.dataset][0] += 1
        counts[e.dataset][1] += e.size
    print(f"Wrote {out_dir}/ro-crate-metadata.json and file_list.tsv ({len(entries)} files)")
    for d, (n, size) in sorted(counts.items()):
        print(f"  {d:32s} {n:6d} files {size / 1e9:10.2f} GB")
    if dropped:
        print(f"  skipped {len(dropped)} duplicate morphology image(s) (same sample, name and size)")
    if args.link == "none":
        print("  files were not linked (--link none): place them under the paths in file_list.tsv before upload")


if __name__ == "__main__":
    main()
