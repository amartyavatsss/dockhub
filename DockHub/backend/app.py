from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import PageBreak, KeepTogether
from reportlab.graphics.shapes import Drawing
from reportlab.graphics.charts.barcharts import VerticalBarChart
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.platypus import (
    SimpleDocTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)
from xml.sax.saxutils import escape

from flask import (

    Flask, render_template, request, send_from_directory,

    abort, Response

)

import urllib.request

import urllib.error

import urllib.parse

import json

import os

import re

import shutil

import subprocess

import tempfile

import uuid

import sys

import math

import csv

import io

from datetime import datetime

from pathlib import Path

from collections import defaultdict



app = Flask(__name__)



BASE_DIR = Path(__file__).resolve().parent

DOCKING_RESULTS_DIR = BASE_DIR / "static" / "docking_results"

DOCKING_RESULTS_DIR.mkdir(parents=True, exist_ok=True)





# ---------------------------------------------------------

# GENERAL HELPERS

# ---------------------------------------------------------



def get_data(url):

    req = urllib.request.Request(

        url, headers={"User-Agent": "DockHub/1.0"}

    )

    with urllib.request.urlopen(req, timeout=30) as response:

        return json.loads(response.read().decode("utf-8"))





def get_bytes(url):

    req = urllib.request.Request(

        url, headers={"User-Agent": "DockHub/1.0"}

    )

    with urllib.request.urlopen(req, timeout=60) as response:

        return response.read()





def get_program_path(name, required=True):

    if name == "vina":

        candidates = [

            Path.home() / "bin" / "vina",

            Path("/opt/homebrew/bin/vina"),

            Path("/usr/local/bin/vina")

        ]

    else:

        candidates = [

            Path(sys.executable).parent / name,

            Path("/opt/homebrew/bin") / name,

            Path("/usr/local/bin") / name

        ]



    found = shutil.which(name)

    if found:

        return found



    for candidate in candidates:

        if candidate.is_file() and os.access(candidate, os.X_OK):

            return str(candidate)

    if not required:

        return None


    raise RuntimeError(

        f"'{name}' was not found. Activate venv311 and check installation."

    )





def run_command(command, timeout=180):

    try:

        result = subprocess.run(

            command,

            capture_output=True,

            text=True,

            timeout=timeout,

            check=False

        )

    except subprocess.TimeoutExpired:

        raise RuntimeError(

            "The preparation or docking process took too long. Try again."

        )



    if result.returncode != 0:

        details = (result.stderr or result.stdout or "").strip()

        raise RuntimeError(details[-3000:] or "A docking tool failed.")



    return result.stdout





# ---------------------------------------------------------

# PUBCHEM HELPERS

# ---------------------------------------------------------



def get_pubchem_cid(compound):

    compound = compound.strip()



    if compound.isdigit():

        url = (

            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"

            + urllib.parse.quote(compound) + "/cids/JSON"

        )

    else:

        url = (

            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"

            + urllib.parse.quote(compound) + "/cids/JSON"

        )



    data = get_data(url)

    cids = data.get("IdentifierList", {}).get("CID", [])



    if not cids:

        raise RuntimeError("No matching PubChem compound was found.")



    return int(cids[0])





def get_compound_name(cid):

    url = (

        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"

        f"{cid}/property/Title/JSON"

    )



    try:

        data = get_data(url)

        return data["PropertyTable"]["Properties"][0].get("Title", str(cid))

    except Exception:

        return str(cid)





# ---------------------------------------------------------

# DRUG DISCOVERY DASHBOARD HELPERS

# ---------------------------------------------------------



def get_compound_properties(compound):

    """Retrieve PubChem molecular properties and Lipinski checks."""



    cid = get_pubchem_cid(compound)



    url = (

        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"

        f"{cid}/property/Title,MolecularFormula,MolecularWeight,"

        "IUPACName,CanonicalSMILES,XLogP,TPSA,"

        "HBondDonorCount,HBondAcceptorCount/JSON"

    )



    data = get_data(url)

    properties = data["PropertyTable"]["Properties"][0]



    weight = properties.get("MolecularWeight")

    xlogp = properties.get("XLogP")

    donors = properties.get("HBondDonorCount")

    acceptors = properties.get("HBondAcceptorCount")



    # Dictionary format: dashboard.html uses candidate.checks.items()

    checks = {

        "Molecular weight (≤ 500 Da)": (

            weight is not None and float(weight) <= 500

        ),

        "XLogP (≤ 5)": (

            xlogp is not None and float(xlogp) <= 5

        ),

        "H-bond donors (≤ 5)": (

            donors is not None and int(donors) <= 5

        ),

        "H-bond acceptors (≤ 10)": (

            acceptors is not None and int(acceptors) <= 10

        )

    }



    available_checks = [

        value for value in [

            weight, xlogp, donors, acceptors

        ] if value is not None

    ]



    violations = sum(

        1 for passed in checks.values() if not passed

    )



    if len(available_checks) < 4:

        assessment = "Insufficient data"

    elif violations == 0:

        assessment = "Pass"

    elif violations == 1:

        assessment = "Review with caution"

    else:

        assessment = "Lower priority"



    title = properties.get("Title", compound)



    return {

        "cid": int(cid),

        "name": title,

        "formula": properties.get(

            "MolecularFormula", "Not available"

        ),



        # Original field names

        "weight": weight,

        "xlogp": xlogp,

        "tpsa": properties.get("TPSA"),

        "donors": donors,

        "acceptors": acceptors,



        # Names expected by dashboard.html

        "molecular_weight": weight,

        "h_bond_donors": donors,

        "h_bond_acceptors": acceptors,



        "iupac": properties.get(

            "IUPACName", "Not available"

        ),

        "smiles": properties.get(

            "ConnectivitySMILES",

            properties.get("CanonicalSMILES", "")

        ),



        "checks": checks,

        "violations": violations,

        "available_checks": len(available_checks),

        "assessment": assessment,



        "best_affinity": None,

        "docking_protein": None,

        "pdb_id": None,

        "protein_title": None,

        "interactions": None

    }





def get_saved_docking_results():

    """Read saved DockHub docking summaries."""



    saved_results = []



    for result_file in DOCKING_RESULTS_DIR.glob("dockhub_*_*/result.json"):

        try:

            data = json.loads(

                result_file.read_text(encoding="utf-8")

            )



            if (

                isinstance(data, dict)

                and str(data.get("job_id", "")).isalnum()

                and data.get("cid") is not None

            ):

                saved_results.append(data)



        except (OSError, ValueError, TypeError):

            continue



    return saved_results

def get_recent_docking_activity(limit=8):
    """Return the latest successful docking jobs for the dashboard."""

    recent_jobs = []

    for result_file in DOCKING_RESULTS_DIR.glob(
        "dockhub_*_*/result.json"
    ):
        try:
            data = json.loads(
                result_file.read_text(encoding="utf-8")
            )

            job_id = data.get("job_id", "")

            if not re.fullmatch(r"[a-f0-9]{32}", job_id):
                continue

            interactions = data.get("interactions") or {}
            counts = interactions.get("counts") or {}

            recent_jobs.append({
                "job_id": job_id,
                "compound": data.get("compound", "Unknown"),
                "cid": data.get("cid", "N/A"),
                "pdb_id": data.get("pdb_id", "N/A"),
                "protein_title": data.get(
                    "protein_title", "Unknown protein"
                ),
                "best_affinity": data.get("best_affinity"),
                "total_contacts": interactions.get(
                    "total_contacts", 0
                ),
                "hydrogen_bonds": counts.get(
                    "hydrogen_bond", 0
                ),
                "hydrophobic": counts.get(
                    "hydrophobic", 0
                ),
                "created_at": data.get("created_at", "")
            })

        except (OSError, ValueError, TypeError):
            continue

    recent_jobs.sort(
        key=lambda item: item["created_at"],
        reverse=True
    )

    return recent_jobs[:limit]



ANALYTICS_DATE_RANGES = {
    "7d": 7,
    "30d": 30,
    "90d": 90,
    "all": None,
}


def parse_docking_created_date(job):
    created_at = str(job.get("created_at") or "")

    try:
        return datetime.fromisoformat(
            created_at.replace("Z", "+00:00")
        ).date()
    except (ValueError, TypeError):
        return None


def get_analytics_jobs(period="all"):
    if period not in ANALYTICS_DATE_RANGES:
        raise ValueError("Unsupported analytics date range.")

    results = []

    for result_file in DOCKING_RESULTS_DIR.glob("dockhub_*_*/result.json"):
        try:
            with open(result_file, "r", encoding="utf-8") as file:
                data = json.load(file)

            if isinstance(data, dict):
                results.append(data)

        except (OSError, json.JSONDecodeError):
            continue

    days = ANALYTICS_DATE_RANGES[period]
    if days is None:
        return results

    from datetime import timedelta

    today = datetime.now().date()
    start_date = today - timedelta(days=days - 1)

    return [
        job for job in results
        if (job_date := parse_docking_created_date(job)) is not None
        and start_date <= job_date <= today
    ]


def get_docking_analytics(period="all"):
    """Build analytics from saved docking jobs within the selected period."""

    results = get_analytics_jobs(period)

    def number(value):
        try:
            return float(value)
        except (TypeError, ValueError):
            return None

    affinities = []

    for job in results:
        affinity = number(job.get("best_affinity"))
        if affinity is not None:
            affinities.append((affinity, job))

    affinities.sort(key=lambda item: item[0])

    unique_compounds = {
        str(job.get("cid") or job.get("compound") or "").strip().lower()
        for job in results
        if job.get("cid") or job.get("compound")
    }

    unique_proteins = {
        str(job.get("pdb_id") or "").strip().upper()
        for job in results
        if job.get("pdb_id")
    }

    interaction_keys = {
        "hydrogen_bond": "Hydrogen bonds",
        "hydrophobic": "Hydrophobic",
        "salt_bridge": "Salt bridges",
        "halogen_contact": "Halogen contacts",
        "metal_coordination": "Metal coordination",
        "other": "Other",
    }

    interaction_totals = {key: 0 for key in interaction_keys}

    for job in results:
        interactions = job.get("interactions") or {}
        counts = interactions.get("counts") or {}

        for key in interaction_keys:
            try:
                interaction_totals[key] += int(counts.get(key, 0) or 0)
            except (TypeError, ValueError):
                pass

    from datetime import timedelta

    today = datetime.now().date()
    trend_labels = []
    trend_values = []
    date_counts = {}

    for job in results:
        job_date = parse_docking_created_date(job)
        if job_date is not None:
            date_counts[job_date] = date_counts.get(job_date, 0) + 1

    days = ANALYTICS_DATE_RANGES[period]
    if days is None:
        earliest = min(date_counts, default=today).replace(day=1)
        month = earliest

        while month <= today.replace(day=1):
            trend_labels.append(month.strftime("%b %Y"))
            trend_values.append(sum(
                count for date, count in date_counts.items()
                if date.year == month.year and date.month == month.month
            ))
            month = month.replace(
                year=month.year + (month.month // 12),
                month=(month.month % 12) + 1
            )
    else:
        start_date = today - timedelta(days=days - 1)
        bucket_days = 1 if days == 7 else 7
        bucket_start = start_date

        while bucket_start <= today:
            bucket_end = min(
                bucket_start + timedelta(days=bucket_days - 1),
                today
            )
            if bucket_days == 1:
                trend_labels.append(bucket_start.strftime("%d %b"))
            else:
                trend_labels.append(
                    f"{bucket_start:%d %b} - {bucket_end:%d %b}"
                )
            trend_values.append(sum(
                count for date, count in date_counts.items()
                if bucket_start <= date <= bucket_end
            ))
            bucket_start = bucket_end + timedelta(days=1)

    top_dockings = []

    for affinity, job in affinities[:8]:
        top_dockings.append({
            "job_id": job.get("job_id", ""),
            "compound": job.get("compound", "Unknown compound"),
            "pdb_id": job.get("pdb_id", "N/A"),
            "protein_title": job.get("protein_title", "Unknown protein"),
            "best_affinity": affinity,
        })

    affinity_labels = [
        f"{job.get('compound', 'Unknown')} ({job.get('pdb_id', 'N/A')})"
        for _, job in affinities[:10]
    ]

    affinity_values = [
        round(value, 3) for value, _ in affinities[:10]
    ]

    mean_affinity = (
        sum(value for value, _ in affinities) / len(affinities)
        if affinities else None
    )

    return {
        "total_jobs": len(results),
        "unique_compounds": len(unique_compounds),
        "unique_proteins": len(unique_proteins),
        "best_affinity": affinities[0][0] if affinities else None,
        "average_affinity": mean_affinity,
        "affinity_labels": affinity_labels,
        "affinity_values": affinity_values,
        "interaction_labels": list(interaction_keys.values()),
        "interaction_values": list(interaction_totals.values()),
        "trend_labels": trend_labels,
        "trend_values": trend_values,
        "top_dockings": top_dockings,
    }

def attach_docking_data(candidate, saved_results):

    """Attach the latest saved docking result for a PubChem CID."""



    matching = [

        item for item in saved_results

        if str(item.get("cid")) == str(candidate["cid"])

    ]



    if not matching:

        return candidate



    matching.sort(

        key=lambda item: item.get("created_at", ""),

        reverse=True

    )



    docking = matching[0]



    candidate["best_affinity"] = docking.get("best_affinity")

    candidate["docking_protein"] = docking.get("pdb_id")

    candidate["pdb_id"] = docking.get("pdb_id")

    candidate["protein_title"] = docking.get("protein_title")

    candidate["interactions"] = docking.get("interactions")



    return candidate





def rank_candidates(candidates):

    """

    Rank candidates by Lipinski violations first, then available Vina

    affinity. A more negative Vina score sorts ahead of a less negative one.

    """



    return sorted(

        candidates,

        key=lambda item: (

            item["violations"]

            if item["available_checks"] == 4 else 99,

            item["best_affinity"] is None,

            (

                float(item["best_affinity"])

                if item["best_affinity"] is not None

                else 0

            )

        )

    )





# ---------------------------------------------------------

# AUTODOCK VINA HELPERS

# ---------------------------------------------------------



def get_affinities(vina_output):

    values = []



    for line in vina_output.splitlines():

        match = re.match(

            r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+", line

        )



        if match:

            values.append({

                "mode": int(match.group(1)),

                "affinity": float(match.group(2))

            })



    return values


def run_vina_with_python(receptor, ligand, box, output_path):

    command = [
        sys.executable,
        str(BASE_DIR / "vina_runner.py"),
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center",
        str(box["center_x"]),
        str(box["center_y"]),
        str(box["center_z"]),
        "--size",
        str(box["size_x"]),
        str(box["size_y"]),
        str(box["size_z"]),
        "--output", str(output_path)
    ]

    try:

        affinities = json.loads(run_command(command, timeout=600))

    except json.JSONDecodeError as error:

        raise RuntimeError(
            "AutoDock Vina returned invalid docking results."
        ) from error

    if not isinstance(affinities, list):

        raise RuntimeError(
            "AutoDock Vina returned invalid docking results."
        )

    return affinities



# ---------------------------------------------------------

# AUTOMATIC BINDING SITE DETECTION

# ---------------------------------------------------------



def detect_binding_box(pdb_text):



    excluded_residues = {

        "HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO",

        "PEG", "PG4", "ACT", "ACE", "FMT", "TRS", "MES",

        "HEP", "DMS", "MPD", "IOD", "CL", "NA", "K", "CA",

        "MG", "ZN", "MN", "FE", "CU", "CO", "NI"

    }



    ligand_atoms = defaultdict(list)

    protein_atoms = []



    for line in pdb_text.splitlines():



        if line.startswith("ATOM  "):

            try:

                x = float(line[30:38])

                y = float(line[38:46])

                z = float(line[46:54])

                protein_atoms.append((x, y, z))

            except ValueError:

                continue



        elif line.startswith("HETATM"):

            try:

                residue_name = line[17:20].strip().upper()

                chain = line[21:22].strip()

                residue_number = line[22:26].strip()

                insertion_code = line[26:27].strip()

                atom_name = line[12:16].strip()

                element = line[76:78].strip().upper()



                if residue_name in excluded_residues:

                    continue



                if element in {"H", "D"}:

                    continue



                altloc = line[16:17].strip()



                if altloc not in {"", "A"}:

                    continue



                x = float(line[30:38])

                y = float(line[38:46])

                z = float(line[46:54])



                key = (

                    residue_name, chain,

                    residue_number, insertion_code

                )



                ligand_atoms[key].append({

                    "atom": atom_name,

                    "element": element,

                    "xyz": (x, y, z)

                })



            except (ValueError, IndexError):

                continue



    candidates = [

        (key, atoms)

        for key, atoms in ligand_atoms.items()

        if len(atoms) >= 6

    ]



    if candidates:

        candidates.sort(

            key=lambda item: len(item[1]),

            reverse=True

        )



        key, atoms = candidates[0]

        coords = [atom["xyz"] for atom in atoms]



        xs = [p[0] for p in coords]

        ys = [p[1] for p in coords]

        zs = [p[2] for p in coords]



        min_x, max_x = min(xs), max(xs)

        min_y, max_y = min(ys), max(ys)

        min_z, max_z = min(zs), max(zs)



        padding = 8.0



        size_x = max(20.0, max_x - min_x + padding)

        size_y = max(20.0, max_y - min_y + padding)

        size_z = max(20.0, max_z - min_z + padding)



        box = {

            "center_x": (min_x + max_x) / 2,

            "center_y": (min_y + max_y) / 2,

            "center_z": (min_z + max_z) / 2,

            "size_x": min(size_x, 60.0),

            "size_y": min(size_y, 60.0),

            "size_z": min(size_z, 60.0)

        }



        return box, {

            "method": "Co-crystallized ligand",

            "ligand_name": key[0],

            "chain": key[1] or "-",

            "residue_number": key[2],

            "atom_count": len(atoms),

            "description": (

                "The search box was centred on a non-water "

                "co-crystallized ligand found in the PDB structure."

            )

        }



    if not protein_atoms:

        raise RuntimeError("No protein coordinates were found in this PDB.")



    xs = [p[0] for p in protein_atoms]

    ys = [p[1] for p in protein_atoms]

    zs = [p[2] for p in protein_atoms]



    ranges = [

        max(xs) - min(xs) + 12.0,

        max(ys) - min(ys) + 12.0,

        max(zs) - min(zs) + 12.0

    ]



    if any(value > 60.0 for value in ranges):

        raise RuntimeError(

            "No co-crystallized ligand was found, and this protein is "

            "too large for the current whole-protein blind-docking box. "

            "Use a protein structure with a known ligand or a smaller "

            "protein domain."

        )



    box = {

        "center_x": (min(xs) + max(xs)) / 2,

        "center_y": (min(ys) + max(ys)) / 2,

        "center_z": (min(zs) + max(zs)) / 2,

        "size_x": max(20.0, ranges[0]),

        "size_y": max(20.0, ranges[1]),

        "size_z": max(20.0, ranges[2])

    }



    return box, {

        "method": "Whole-protein blind docking",

        "ligand_name": "Not found",

        "chain": "-",

        "residue_number": "-",

        "atom_count": 0,

        "description": (

            "No suitable co-crystallized ligand was found. "

            "The box covers the protein's coordinate range; this is "

            "a blind-docking fallback, not a predicted binding pocket."

        )

    }





# ---------------------------------------------------------

# PROTEIN INFORMATION

# ---------------------------------------------------------



def get_protein_info(pdb_id):

    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

    data = get_data(url)



    return {

        "id": pdb_id,

        "title": data.get("struct", {}).get(

            "title", "Not available"

        )

    }





# ---------------------------------------------------------

# PROTEIN-LIGAND INTERACTION ANALYSIS

# ---------------------------------------------------------



def get_pdb_element(line):



    element = line[76:78].strip().upper()



    if element:

        return element



    atom_name = line[12:16].strip().upper()

    atom_name = re.sub(r"^[0-9]+", "", atom_name)



    if not atom_name:

        return ""



    if atom_name[:2] in {

        "CL", "BR", "FE", "ZN", "MG", "MN", "CA", "NA", "CU"

    }:

        return atom_name[:2]



    return atom_name[0]





def parse_pdb_atoms(pdb_text, protein=False):



    atoms = []



    for line in pdb_text.splitlines():



        if not line.startswith(("ATOM  ", "HETATM")):

            continue



        try:

            element = get_pdb_element(line)



            if element in {"H", "D"}:

                continue



            x = float(line[30:38])

            y = float(line[38:46])

            z = float(line[46:54])



            atom_name = line[12:16].strip()

            residue_name = line[17:20].strip().upper()

            chain = line[21:22].strip() or "-"

            residue_number = line[22:26].strip()

            insertion_code = line[26:27].strip()



            if protein:

                if not line.startswith("ATOM  "):

                    continue



                residue_key = (

                    residue_name,

                    chain,

                    residue_number,

                    insertion_code

                )

            else:

                residue_key = None



            atoms.append({

                "atom": atom_name,

                "element": element,

                "xyz": (x, y, z),

                "residue": residue_name,

                "chain": chain,

                "residue_number": residue_number,

                "insertion_code": insertion_code,

                "residue_key": residue_key

            })



        except (ValueError, IndexError):

            continue



    return atoms





def atom_distance(a, b):

    dx = a[0] - b[0]

    dy = a[1] - b[1]

    dz = a[2] - b[2]



    return math.sqrt(dx * dx + dy * dy + dz * dz)





def classify_interaction(protein_atom, ligand_atom, distance):
    """Classify approximate protein-ligand contacts by atom types and distance.

    These are screening heuristics, not experimentally confirmed interactions.
    """

    protein_element = protein_atom["element"].upper()
    ligand_element = ligand_atom["element"].upper()
    residue = protein_atom["residue"].upper()
    protein_name = protein_atom["atom"].strip().upper()

    # Metal coordination candidates.
    metals = {"FE", "ZN", "MG", "MN", "CA", "CU", "CO", "NI"}
    if (
        protein_element in metals
        and ligand_element in {"N", "O", "S"}
        and distance <= 2.8
    ):
        return "metal_coordination"

    # Possible halogen contacts. Directionality is not evaluated here.
    if (
        ligand_element in {"CL", "BR", "I"}
        and protein_element in {"N", "O", "S"}
        and distance <= 3.8
    ):
        return "halogen_contact"

    # Possible salt-bridge contacts at charged side-chain atoms.
    acidic_atoms = {
        "ASP": {"OD1", "OD2"},
        "GLU": {"OE1", "OE2"}
    }
    basic_atoms = {
        "LYS": {"NZ"},
        "ARG": {"NE", "NH1", "NH2"}
    }
    charged_atom = (
        protein_name in acidic_atoms.get(residue, set())
        or protein_name in basic_atoms.get(residue, set())
    )
    if charged_atom and ligand_element in {"N", "O"} and distance <= 4.0:
        return "salt_bridge"

    # Approximate hydrogen-bond-capable heavy-atom proximity.
    if (
        protein_element in {"N", "O", "S"}
        and ligand_element in {"N", "O", "S"}
        and 2.4 <= distance <= 3.5
    ):
        return "hydrogen_bond"

    if (
        protein_element in {"C", "S"}
        and ligand_element in {"C", "S"}
        and distance <= 4.0
    ):
        return "hydrophobic"

    if distance <= 4.0:
        return "other"

    return None


def analyze_protein_ligand_interactions(protein_path, ligand_path):



    protein_text = Path(protein_path).read_text(

        encoding="utf-8",

        errors="replace"

    )



    ligand_text = Path(ligand_path).read_text(

        encoding="utf-8",

        errors="replace"

    )



    protein_atoms = parse_pdb_atoms(

        protein_text,

        protein=True

    )



    ligand_atoms = parse_pdb_atoms(

        ligand_text,

        protein=False

    )



    if not protein_atoms:

        raise RuntimeError(

            "Interaction analysis could not find protein atoms."

        )



    if not ligand_atoms:

        raise RuntimeError(

            "Interaction analysis could not find ligand atoms."

        )



    residue_data = {}

    interaction_lines = []



    counts = {
        "hydrogen_bond": 0,
        "hydrophobic": 0,
        "salt_bridge": 0,
        "halogen_contact": 0,
        "metal_coordination": 0,
        "other": 0
    }



    for protein_atom in protein_atoms:



        residue_key = protein_atom["residue_key"]



        if residue_key not in residue_data:

            residue_data[residue_key] = {

                "residue": protein_atom["residue"],

                "chain": protein_atom["chain"],

                "residue_number": protein_atom["residue_number"],

                "insertion_code": protein_atom["insertion_code"],

                "min_distance": float("inf"),

                "types": set(),

                "contact_count": 0

            }



        residue_info = residue_data[residue_key]



        for ligand_atom in ligand_atoms:



            distance = atom_distance(

                protein_atom["xyz"],

                ligand_atom["xyz"]

            )



            if distance > 4.0:

                continue



            residue_info["min_distance"] = min(

                residue_info["min_distance"],

                distance

            )



            interaction_type = classify_interaction(

                protein_atom,

                ligand_atom,

                distance

            )



            if interaction_type is None:

                continue



            counts[interaction_type] += 1

            residue_info["types"].add(interaction_type)

            residue_info["contact_count"] += 1



            interaction_lines.append({

                "type": interaction_type,

                "distance": round(distance, 2),

                "protein_atom": protein_atom["atom"],

                "ligand_atom": ligand_atom["atom"],

                "residue": protein_atom["residue"],

                "chain": protein_atom["chain"],

                "residue_number": protein_atom["residue_number"],

                "start": {

                    "x": protein_atom["xyz"][0],

                    "y": protein_atom["xyz"][1],

                    "z": protein_atom["xyz"][2]

                },

                "end": {

                    "x": ligand_atom["xyz"][0],

                    "y": ligand_atom["xyz"][1],

                    "z": ligand_atom["xyz"][2]

                }

            })



    residue_contacts = []



    for item in residue_data.values():



        if item["min_distance"] == float("inf"):

            continue



        if item["contact_count"] == 0:

            continue



        types = sorted(item["types"])



        residue_contacts.append({

            "residue": item["residue"],

            "chain": item["chain"],

            "residue_number": item["residue_number"],

            "insertion_code": item["insertion_code"],

            "distance": round(item["min_distance"], 2),

            "types": types,

            "interaction_label": ", ".join(

                t.replace("_", " ").title() for t in types

            ),

            "contact_count": item["contact_count"]

        })



    residue_contacts.sort(

        key=lambda item: item["distance"]

    )



    interaction_lines.sort(

        key=lambda item: item["distance"]

    )



    interaction_lines = interaction_lines[:100]



    highlight_residues = []



    for item in residue_contacts:

        highlight_residues.append({

            "residue": item["residue"],

            "chain": item["chain"],

            "residue_number": item["residue_number"],

            "insertion_code": item["insertion_code"],

            "distance": item["distance"]

        })



    return {

        "counts": counts,

        "total_contacts": sum(counts.values()),

        "residue_contacts": residue_contacts,

        "interaction_lines": interaction_lines,

        "highlight_residues": highlight_residues,

        "protein_atom_count": len(protein_atoms),

        "ligand_atom_count": len(ligand_atoms)

    }





# ---------------------------------------------------------

# HOME PAGE

# ---------------------------------------------------------



@app.route("/")

def home():

    return render_template("index.html")





# ---------------------------------------------------------

# PROTEIN EXPLORER

# ---------------------------------------------------------



@app.route("/protein", methods=["GET", "POST"])
def protein_explorer():

    protein = None
    error = None

    if request.method == "POST":

        pdb_id = request.form.get("pdb_id", "").strip().upper()

        if len(pdb_id) != 4 or not pdb_id.isalnum():
            error = "Please enter a valid 4-character PDB ID."

        else:
            try:
                data = get_data(
                    f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
                )

                info = data.get("rcsb_entry_info", {})

                # -----------------------------
                # EXPERIMENTAL METHOD
                # -----------------------------
                methods = info.get("experimental_method", [])

                if isinstance(methods, str):
                    methods = [methods]

                method = ", ".join(
                    str(m).replace("_", " ").upper()
                    for m in methods
                ) if methods else "Not available"

                # -----------------------------
                # RESOLUTION
                # -----------------------------
                resolutions = info.get("resolution_combined", [])

                if not isinstance(resolutions, list):
                    resolutions = [resolutions]

                valid_resolutions = [
                    float(r) for r in resolutions
                    if r is not None
                ]

                resolution = (
                    f"{min(valid_resolutions):.1f} Å"
                    if valid_resolutions
                    else "Not available"
                )

                # -----------------------------
                # POLYMER ENTITY INFORMATION
                # -----------------------------
                identifiers = data.get(
                    "rcsb_entry_container_identifiers", {}
                )

                entity_ids = identifiers.get("polymer_entity_ids", [])

                molecular_weight = "Not available"
                amino_acids = "Not available"
                organism = "Not available"
                chain_count = 0

                total_entity_weight = 0.0
                total_sequence_length = 0

                for entity_id in entity_ids:

                    entity_data = get_data(
                        "https://data.rcsb.org/rest/v1/core/"
                        f"polymer_entity/{pdb_id}/{entity_id}"
                    )

                    entity_identifiers = entity_data.get(
                        "rcsb_polymer_entity_container_identifiers", {}
                    )

                    asym_ids = entity_identifiers.get("asym_ids", [])
                    chain_count += len(asym_ids)

                    entity_info = entity_data.get(
                        "rcsb_polymer_entity", {}
                    )

                    entity_poly = entity_data.get("entity_poly", {})

                    # Molecular weight of this polymer entity (Da)
                    weight = entity_info.get("formula_weight")

                    if weight is not None:
                        try:
                            total_entity_weight += float(weight)
                        except (TypeError, ValueError):
                            pass

                    # Sequence length
                    length = entity_poly.get(
                        "rcsb_sample_sequence_length"
                    )

                    if length is None:
                        sequence = entity_poly.get(
                            "pdbx_seq_one_letter_code_can", ""
                        )

                        if sequence:
                            length = len("".join(sequence.split()))

                    if length is not None:
                        try:
                            total_sequence_length += int(length)
                        except (TypeError, ValueError):
                            pass

                    # Organism
                    if organism == "Not available":

                        sources = entity_data.get("entity_src_gen", [])

                        if not sources:
                            sources = entity_data.get("entity_src_nat", [])

                        if isinstance(sources, list) and sources:
                            source = sources[0]

                            organism = (
                                source.get("pdbx_gene_src_scientific_name")
                                or source.get("pdbx_organism_scientific")
                                or "Not available"
                            )

                # -----------------------------
                # TOTAL MOLECULAR WEIGHT
                # -----------------------------
                entry_weight = info.get("polymer_molecular_weight")

                try:
                    if entry_weight is not None and float(entry_weight) > 0:
                        molecular_weight = (
                            f"{float(entry_weight) / 1000:,.2f} kDa"
                        )

                    elif total_entity_weight > 0:
                        molecular_weight = (
                            f"{total_entity_weight / 1000:,.2f} kDa"
                        )

                except (TypeError, ValueError):
                    if total_entity_weight > 0:
                        molecular_weight = (
                            f"{total_entity_weight / 1000:,.2f} kDa"
                        )

                # -----------------------------
                # AMINO ACID COUNT
                # -----------------------------
                if total_sequence_length > 0:
                    amino_acids = str(total_sequence_length)

                # -----------------------------
                # FINAL PROTEIN DATA
                # -----------------------------
                protein = {
                    "id": pdb_id,

                    "title": data.get(
                        "struct", {}
                    ).get("title", "Not available"),

                    "method": method,

                    "resolution": resolution,

                    "molecular_weight": molecular_weight,

                    "amino_acids": amino_acids,

                    "organism": organism,

                    "chains": (
                        chain_count if chain_count > 0
                        else "Not available"
                    )
                }

            except Exception as e:
                print("Protein data error:", e)

                error = (
                    "Could not retrieve protein data. "
                    "Check the PDB ID and internet connection."
                )

    return render_template(
        "protein.html",
        protein=protein,
        error=error
    )

# ---------------------------------------------------------

# DRUG DATABASE

# ---------------------------------------------------------



@app.route("/drug", methods=["GET", "POST"])

def drug_explorer():



    drug = None

    error = None



    if request.method == "POST":



        drug_name = request.form.get(

            "drug_name", ""

        ).strip()



        if not drug_name:

            error = "Please enter a drug name."



        else:

            try:

                search_url = (

                    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"

                    + urllib.parse.quote(drug_name) + "/cids/JSON"

                )



                search_data = get_data(search_url)

                cid = search_data["IdentifierList"]["CID"][0]



                properties_url = (

                    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"

                    f"{cid}/property/Title,MolecularFormula,MolecularWeight,"

                    "IUPACName,CanonicalSMILES,XLogP,TPSA,"

                    "HBondDonorCount,HBondAcceptorCount/JSON"

                )



                properties_data = get_data(properties_url)



                properties = properties_data[

                    "PropertyTable"

                ]["Properties"][0]



                drug = {

                    "name": properties.get(

                        "Title", drug_name

                    ),

                    "cid": cid,

                    "formula": properties.get(

                        "MolecularFormula", "Not available"

                    ),

                    "weight": properties.get(

                        "MolecularWeight", "Not available"

                    ),

                    "iupac": properties.get(

                        "IUPACName", "Not available"

                    ),

                    "smiles": properties.get(

                        "ConnectivitySMILES",

                        properties.get(

                            "CanonicalSMILES", "Not available"

                        )

                    ),

                    "xlogp": properties.get("XLogP"),

                    "tpsa": properties.get("TPSA"),

                    "donors": properties.get("HBondDonorCount"),

                    "acceptors": properties.get("HBondAcceptorCount")

                }



            except Exception as e:

                print("Drug search error:", e)



                error = (

                    "Could not retrieve compound information. "

                    "Check the drug name."

                )



    return render_template(

        "drug.html",

        drug=drug,

        error=error

    )





# ---------------------------------------------------------

# MOLECULAR DOCKING

# ---------------------------------------------------------



@app.route("/docking", methods=["GET", "POST"])

def molecular_docking():



    error = None

    result = None



    if request.method == "POST":



        pdb_id = request.form.get(

            "pdb_id", ""

        ).strip().upper()



        compound = request.form.get(

            "compound", ""

        ).strip()



        try:



            if len(pdb_id) != 4 or not pdb_id.isalnum():

                raise ValueError(

                    "Enter a valid 4-character PDB ID."

                )



            if not compound:

                raise ValueError(

                    "Enter a compound name or PubChem CID."

                )



            vina_program = get_program_path("vina", required=False)

            receptor_program = get_program_path(

                "mk_prepare_receptor.py"

            )

            ligand_program = get_program_path(

                "mk_prepare_ligand.py"

            )

            obabel_program = get_program_path("obabel")



            job_id = uuid.uuid4().hex



            job_dir = Path(tempfile.mkdtemp(

                prefix=f"dockhub_{job_id}_",

                dir=str(DOCKING_RESULTS_DIR)

            ))



            try:



                pdb_url = (

                    "https://files.rcsb.org/download/"

                    + pdb_id + ".pdb"

                )



                protein_bytes = get_bytes(pdb_url)



                pdb_text = protein_bytes.decode(

                    "utf-8",

                    errors="replace"

                )



                if "ATOM" not in pdb_text:

                    raise RuntimeError(

                        "No protein coordinates were found."

                    )



                box, pocket_info = detect_binding_box(pdb_text)



                cleaned_lines = []



                for line in pdb_text.splitlines():

                    if (

                        line.startswith("ATOM  ")

                        or line.startswith("TER")

                    ):

                        cleaned_lines.append(line)



                if not cleaned_lines:

                    raise RuntimeError(

                        "No standard protein atoms were found."

                    )



                cleaned_lines.append("END")



                protein_path = job_dir / "protein.pdb"



                protein_path.write_text(

                    "\n".join(cleaned_lines) + "\n",

                    encoding="utf-8"

                )



                cid = get_pubchem_cid(compound)

                compound_name = get_compound_name(cid)



                sdf_url = (

                    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"

                    "compound/cid/"

                    f"{cid}/SDF?record_type=3d"

                )



                sdf_bytes = get_bytes(sdf_url)



                if (

                    b"$$$$" not in sdf_bytes

                    or (

                        b"V2000" not in sdf_bytes

                        and b"V3000" not in sdf_bytes

                    )

                ):

                    raise RuntimeError(

                        "PubChem did not return a usable 3D structure "

                        "for this compound. Try another compound."

                    )



                ligand_sdf = job_dir / "ligand.sdf"

                ligand_sdf.write_bytes(sdf_bytes)



                ligand_pdbqt = job_dir / "ligand.pdbqt"



                run_command([

                    ligand_program,

                    "-i", str(ligand_sdf),

                    "-o", str(ligand_pdbqt)

                ], timeout=120)



                if not ligand_pdbqt.exists():

                    raise RuntimeError(

                        "Ligand preparation failed."

                    )



                receptor_pdbqt = job_dir / "receptor.pdbqt"

                receptor_prefix = job_dir / "receptor"



                run_command([

                    receptor_program,

                    "--read_pdb", str(protein_path),

                    "-o", str(receptor_prefix),

                    "--box_center",

                    str(box["center_x"]),

                    str(box["center_y"]),

                    str(box["center_z"]),

                    "--box_size",

                    str(box["size_x"]),

                    str(box["size_y"]),

                    str(box["size_z"]),

                    "-p",

                    "--allow_bad_res",

                    "--default_altloc", "A"

                ], timeout=180)



                if not receptor_pdbqt.exists():

                    raise RuntimeError(

                        "Receptor preparation failed."

                    )



                docked_pdbqt = job_dir / "docked_poses.pdbqt"



                if vina_program:

                    vina_output = run_command([

                        vina_program,

                        "--receptor", str(receptor_pdbqt),

                        "--ligand", str(ligand_pdbqt),

                        "--center_x", str(box["center_x"]),

                        "--center_y", str(box["center_y"]),

                        "--center_z", str(box["center_z"]),

                        "--size_x", str(box["size_x"]),

                        "--size_y", str(box["size_y"]),

                        "--size_z", str(box["size_z"]),

                        "--exhaustiveness", "8",

                        "--num_modes", "9",

                        "--energy_range", "20",

                        "--out", str(docked_pdbqt)

                    ], timeout=600)

                    affinities = get_affinities(vina_output)

                else:

                    affinities = run_vina_with_python(

                        receptor_pdbqt,

                        ligand_pdbqt,

                        box,

                        docked_pdbqt

                    )



                if (

                    not affinities

                    or not docked_pdbqt.exists()

                ):

                    raise RuntimeError(

                        "AutoDock Vina did not return a docking pose."

                    )



                lines = docked_pdbqt.read_text(

                    errors="replace"

                ).splitlines()



                inside_first_model = False

                pose_lines = []



                for line in lines:



                    if line.startswith("MODEL"):



                        if not inside_first_model:

                            inside_first_model = True

                            continue



                        break



                    if inside_first_model:



                        if line.startswith("ENDMDL"):

                            break



                        pose_lines.append(line)



                if not pose_lines:

                    pose_lines = [

                        line for line in lines

                        if line.startswith((

                            "ATOM", "HETATM", "ROOT",

                            "BRANCH", "ENDBRANCH", "TORSDOF"

                        ))

                    ]



                if not pose_lines:

                    raise RuntimeError(

                        "Could not extract the best docking pose."

                    )



                best_pose_pdbqt = job_dir / "best_pose.pdbqt"



                best_pose_pdbqt.write_text(

                    "\n".join(pose_lines) + "\n",

                    encoding="utf-8"

                )



                ligand_pose_pdb = job_dir / "ligand_pose.pdb"



                run_command([

                    obabel_program,

                    str(best_pose_pdbqt),

                    "-O", str(ligand_pose_pdb)

                ], timeout=60)



                if not ligand_pose_pdb.exists():

                    raise RuntimeError(

                        "Could not convert the docked ligand pose."

                    )



                interactions = analyze_protein_ligand_interactions(

                    protein_path,

                    ligand_pose_pdb

                )



                result = {

                    "job_id": job_id,

                    "pdb_id": pdb_id,

                    "protein_title": get_protein_info(

                        pdb_id

                    )["title"],

                    "compound": compound_name,

                    "cid": cid,

                    "best_affinity": affinities[0]["affinity"],

                    "affinities": affinities,

                    "box": box,

                    "pocket": pocket_info,

                    "interactions": interactions,

                    "protein_url": (

                        f"/docking-file/{job_id}/protein.pdb"

                    ),

                    "ligand_url": (

                        f"/docking-file/{job_id}/ligand_pose.pdb"

                    )

                }



                result["created_at"] = datetime.now().isoformat()



                result_file = job_dir / "result.json"



                result_file.write_text(

                    json.dumps(result, indent=2),

                    encoding="utf-8"

                )



                print("Docking result saved:", result_file)



            except Exception:

                shutil.rmtree(

                    job_dir,

                    ignore_errors=True

                )

                raise



        except ValueError as e:

            error = str(e)



        except urllib.error.HTTPError as e:



            print("Docking HTTP error:", e)



            error = (

                "The protein or compound could not be found. "

                "Check the PDB ID and compound name/CID."

                if e.code == 404

                else f"A database returned HTTP error {e.code}."

            )



        except Exception as e:



            print("Docking error:", e)



            error = (

                str(e)

                or "Docking failed. Check your inputs."

            )



    return render_template(

        "docking.html",

        error=error,

        result=result

    )


# ---------------------------------------------------------
# BATCH MOLECULAR DOCKING
# ---------------------------------------------------------

@app.route("/batch-docking", methods=["GET", "POST"])
def batch_docking():

    results = []
    errors = []
    pdb_id = ""

    if request.method == "POST":

        pdb_id = request.form.get(
            "pdb_id", ""
        ).strip().upper()

        compounds_text = request.form.get(
            "compounds", ""
        ).strip()

        compounds = [
            item.strip()
            for item in re.split(r"[\n,;]+", compounds_text)
            if item.strip()
        ]

        if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
            errors.append("Enter a valid 4-character PDB ID.")

        elif not compounds:
            errors.append("Enter at least one compound.")

        elif len(compounds) > 10:
            errors.append("You can dock a maximum of 10 compounds.")

        else:

            for compound in compounds:

                try:
                    # Record existing results before docking.
                    existing = set(
                        DOCKING_RESULTS_DIR.glob(
                            "dockhub_*_*/result.json"
                        )
                    )

                    # Reuse the existing single-docking workflow.
                    # This keeps all preparation, Vina settings,
                    # binding-site detection and interaction analysis
                    # consistent with normal docking.

                    with app.test_client() as client:

                        response = client.post(
                            "/docking",
                            data={
                                "pdb_id": pdb_id,
                                "compound": compound
                            }
                        )

                    # Find the result created by this docking run.
                    new_files = [
                        path for path in
                        DOCKING_RESULTS_DIR.glob(
                            "dockhub_*_*/result.json"
                        )
                        if path not in existing
                    ]

                    if not new_files:
                        errors.append(
                            f"{compound}: Docking failed. "
                            "Check the compound and PDB ID."
                        )
                        continue

                    result_file = max(
                        new_files,
                        key=lambda path: path.stat().st_mtime
                    )

                    docking_result = json.loads(
                        result_file.read_text(encoding="utf-8")
                    )

                    results.append(docking_result)

                except Exception as e:

                    print(
                        "Batch docking error:",
                        compound,
                        e
                    )

                    errors.append(
                        f"{compound}: {str(e)}"
                    )

            # Most negative predicted affinity comes first.
            results.sort(
                key=lambda item: float(
                    item.get("best_affinity", 0)
                )
            )

            for index, item in enumerate(results, start=1):
                item["batch_rank"] = index

    return render_template(
        "batch_docking.html",
        results=results,
        errors=errors,
        pdb_id=pdb_id
    )




# ---------------------------------------------------------

# SERVE DOCKING VISUALIZATION FILES

# ---------------------------------------------------------



@app.route("/docking-file/<job_id>/<filename>")

def docking_file(job_id, filename):



    if not re.fullmatch(r"[a-f0-9]{32}", job_id):

        abort(404)



    if filename not in {

        "protein.pdb",

        "ligand_pose.pdb"

    }:

        abort(404)



    matches = list(

        DOCKING_RESULTS_DIR.glob(

            f"dockhub_{job_id}_*"

        )

    )



    if not matches:

        abort(404)



    job_dir = matches[0].resolve()



    if DOCKING_RESULTS_DIR.resolve() not in job_dir.parents:

        abort(404)



    file_path = job_dir / filename



    if not file_path.is_file():

        abort(404)



    return send_from_directory(

        job_dir,

        filename,

        mimetype="text/plain"

    )





# ---------------------------------------------------------

# INDEPENDENT 3D VISUALIZATION

# ---------------------------------------------------------



# ---------------------------------------------------------
# INDEPENDENT 3D VISUALIZATION
# ---------------------------------------------------------

def get_visualization_docking_jobs():
    """Load saved docking jobs for the visualization selector."""

    jobs = []

    for result_file in DOCKING_RESULTS_DIR.glob("dockhub_*_*/result.json"):
        try:
            data = json.loads(
                result_file.read_text(encoding="utf-8")
            )

            job_id = data.get("job_id", "")

            if not re.fullmatch(r"[a-f0-9]{32}", job_id):
                continue

            jobs.append({
                "job_id": job_id,
                "pdb_id": data.get("pdb_id", "Unknown"),
                "compound": data.get("compound", "Unknown"),
                "affinity": data.get("best_affinity", "N/A"),
                "created_at": data.get("created_at", "")
            })

        except Exception as e:
            print("Could not load visualization job:", e)

    jobs.sort(
        key=lambda item: item["created_at"],
        reverse=True
    )

    return jobs


@app.route("/visualization", methods=["GET", "POST"])
def visualization():

    protein = None
    error = None

    if request.method == "POST":

        pdb_id = request.form.get(
            "pdb_id", ""
        ).strip().upper()

        if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
            error = "Please enter a valid 4-character PDB ID."

        else:
            try:
                data = get_data(
                    f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
                )

                info = data.get("rcsb_entry_info", {})

                methods = info.get("experimental_method", [])
                resolutions = info.get("resolution_combined", [])

                pdb_text = get_bytes(
                    f"https://files.rcsb.org/download/{pdb_id}.pdb"
                ).decode("utf-8", errors="replace")

                atom_count = 0
                chains = set()
                residues = set()

                for line in pdb_text.splitlines():

                    if line.startswith("ATOM  "):

                        atom_count += 1

                        chain = line[21:22].strip() or "-"
                        chains.add(chain)

                        residue_key = (
                            line[21:22],
                            line[22:26],
                            line[26:27],
                            line[17:20]
                        )

                        residues.add(residue_key)

                if atom_count == 0:
                    raise RuntimeError(
                        "No protein atoms were found in this structure."
                    )

                protein = {
                    "id": pdb_id,
                    "title": data.get("struct", {}).get(
                        "title", "Not available"
                    ),
                    "method": (
                        ", ".join(methods)
                        if methods else "Not available"
                    ),
                    "resolution": (
                        ", ".join(str(r) for r in resolutions) + " Å"
                        if resolutions else "Not available"
                    ),
                    "atoms": atom_count,
                    "chains": len(chains),
                    "residues": len(residues),
                    "structure_url": (
                        f"/visualization-structure/{pdb_id}"
                    )
                }

            except urllib.error.HTTPError as e:

                print("Visualization HTTP error:", e)

                error = (
                    "Protein structure not found. "
                    "Please check the PDB ID."
                    if e.code == 404
                    else "Unable to retrieve the protein structure."
                )

            except Exception as e:

                print("Visualization error:", e)
                error = str(e)

    return render_template(
        "visualization.html",
        protein=protein,
        error=error,
        docking=None,
        docking_jobs=get_visualization_docking_jobs()
    )


# ---------------------------------------------------------
# SAVED DOCKING JOB VISUALIZATION
# ---------------------------------------------------------

@app.route("/visualization/docking/<job_id>")
def visualize_docking_job(job_id):

    if not re.fullmatch(r"[a-f0-9]{32}", job_id):
        abort(404)

    matches = list(
        DOCKING_RESULTS_DIR.glob(f"dockhub_{job_id}_*")
    )

    if not matches:
        abort(404)

    job_dir = matches[0].resolve()

    if DOCKING_RESULTS_DIR.resolve() not in job_dir.parents:
        abort(404)

    result_file = job_dir / "result.json"

    if not result_file.is_file():
        abort(404)

    try:
        result = json.loads(
            result_file.read_text(encoding="utf-8")
        )

        if result.get("job_id") != job_id:
            abort(404)

        protein_file = job_dir / "protein.pdb"
        ligand_file = job_dir / "ligand_pose.pdb"

        if not protein_file.is_file() or not ligand_file.is_file():
            abort(404)

        protein_text = protein_file.read_text(
            encoding="utf-8",
            errors="replace"
        )

        protein_atoms = sum(
            1 for line in protein_text.splitlines()
            if line.startswith("ATOM  ")
        )

        if protein_atoms == 0:
            abort(404)

        protein = {
            "id": result.get("pdb_id", "Unknown"),
            "title": result.get("protein_title", "Docked protein"),
            "chains": "Docking structure",
            "residues": "Docking structure",
            "atoms": protein_atoms,
            "method": "DockHub molecular docking",
            "resolution": "Not applicable",
            "structure_url": f"/docking-file/{job_id}/protein.pdb"
        }

        result["protein_url"] = (
            f"/docking-file/{job_id}/protein.pdb"
        )

        result["ligand_url"] = (
            f"/docking-file/{job_id}/ligand_pose.pdb"
        )

        return render_template(
            "visualization.html",
            protein=protein,
            error=None,
            docking=result,
            docking_jobs=get_visualization_docking_jobs()
        )

    except Exception as e:
        print("Docking visualization error:", e)
        abort(404)


# ---------------------------------------------------------
# DOCKING STRUCTURE FILE SERVER
# ---------------------------------------------------------



# ---------------------------------------------------------
# RCSB PDB STRUCTURE FILE SERVER
# ---------------------------------------------------------

@app.route("/visualization-structure/<pdb_id>")
def visualization_structure(pdb_id):

    if not re.fullmatch(r"[A-Z0-9]{4}", pdb_id):
        abort(404)

    try:
        structure = get_bytes(
            f"https://files.rcsb.org/download/{pdb_id}.pdb"
        )

        return app.response_class(
            structure,
            mimetype="chemical/x-pdb"
        )

    except Exception as e:
        print("Structure download error:", e)
        abort(404)






# ---------------------------------------------------------

# DRUG DISCOVERY DASHBOARD

# ---------------------------------------------------------


@app.route("/analytics")
def analytics():
    period = request.args.get("range", "all")
    if period not in ANALYTICS_DATE_RANGES:
        abort(400)

    analytics_data = get_docking_analytics(period)

    return render_template(
        "analytics.html",
        analytics=analytics_data,
        selected_range=period
    )


@app.route("/analytics/export.csv")
def download_analytics_csv():
    period = request.args.get("range", "all")
    if period not in ANALYTICS_DATE_RANGES:
        abort(400)

    results = get_analytics_jobs(period)

    def number(value):
        try:
            return float(value)
        except (TypeError, ValueError):
            return None

    def csv_text(value):
        text = "" if value is None else str(value)
        if text.lstrip(" \t\r\n").startswith(("=", "+", "-", "@")):
            return "'" + text
        return text

    ranked_results = [
        (number(job.get("best_affinity")), job)
        for job in results
    ]
    ranked_results.sort(
        key=lambda item: (
            item[0] is None,
            item[0] if item[0] is not None else 0
        )
    )

    output = io.StringIO(newline="")
    writer = csv.writer(output)
    writer.writerow([
        "Rank",
        "Compound",
        "PubChem CID",
        "PDB ID",
        "Protein",
        "Best Vina Affinity (kcal/mol)",
        "Docking Poses",
        "Hydrogen Bonds",
        "Hydrophobic Contacts",
        "Salt Bridges",
        "Halogen Contacts",
        "Metal Coordination",
        "Other Contacts",
        "Created At",
    ])

    for rank, (affinity, job) in enumerate(ranked_results, start=1):
        interactions = job.get("interactions")
        if not isinstance(interactions, dict):
            interactions = {}
        counts = interactions.get("counts")
        if not isinstance(counts, dict):
            counts = {}
        poses = job.get("affinities")
        if not isinstance(poses, list):
            poses = []

        writer.writerow([
            rank if affinity is not None else "",
            csv_text(job.get("compound")),
            csv_text(job.get("cid")),
            csv_text(job.get("pdb_id")),
            csv_text(job.get("protein_title")),
            affinity if affinity is not None else "",
            len(poses),
            csv_text(counts.get("hydrogen_bond", 0)),
            csv_text(counts.get("hydrophobic", 0)),
            csv_text(counts.get("salt_bridge", 0)),
            csv_text(counts.get("halogen_contact", 0)),
            csv_text(counts.get("metal_coordination", 0)),
            csv_text(counts.get("other", 0)),
            csv_text(job.get("created_at")),
        ])

    response = Response(output.getvalue(), mimetype="text/csv")
    response.headers["Content-Disposition"] = (
        f"attachment; filename=DockHub_Analytics_{period}.csv"
    )
    return response


@app.route("/dashboard", methods=["GET", "POST"])
def dashboard():

    candidates = []
    errors = []
    report_id = None

    if request.method == "POST":

        compounds_text = request.form.get(
            "compounds", ""
        ).strip()

        compounds = [
            item.strip()
            for item in re.split(r"[\n,;]+", compounds_text)
            if item.strip()
        ]

        if not compounds:
            errors.append("Enter at least one compound.")

        elif len(compounds) > 10:
            errors.append("You can analyse up to 10 compounds at a time.")

        else:
            saved_results = get_saved_docking_results()

            for compound in compounds:

                try:
                    candidate = get_compound_properties(compound)

                    candidate = attach_docking_data(
                        candidate,
                        saved_results
                    )

                    candidates.append(candidate)

                except Exception as e:
                    print("Dashboard compound error:", compound, e)

                    errors.append(
                        f"{compound}: {str(e)}"
                    )

            candidates = rank_candidates(candidates)

            for index, candidate in enumerate(candidates, start=1):
                candidate["rank"] = index

            if candidates:

                report_id = uuid.uuid4().hex

                report_file = (
                    DOCKING_RESULTS_DIR
                    / f"dashboard_{report_id}.json"
                )

                report_data = {
                    "report_id": report_id,
                    "created_at": datetime.now().isoformat(),
                    "candidates": candidates
                }

                report_file.write_text(
                    json.dumps(report_data, indent=2),
                    encoding="utf-8"
                )

    # Get the latest successful docking jobs
    recent_dockings = get_recent_docking_activity(limit=8)

    return render_template(
        "dashboard.html",
        candidates=candidates,
        errors=errors,
        report_id=report_id,
        recent_dockings=recent_dockings
    )


# ---------------------------------------------------------

# DOWNLOAD DASHBOARD RESEARCH REPORT

# ---------------------------------------------------------



@app.route("/dashboard/report/<report_id>")

def download_dashboard_report(report_id):



    if not re.fullmatch(r"[a-f0-9]{32}", report_id):

        abort(404)



    report_file = (

        DOCKING_RESULTS_DIR

        / f"dashboard_{report_id}.json"

    )



    if not report_file.is_file():

        abort(404)



    try:

        report_data = json.loads(

            report_file.read_text(encoding="utf-8")

        )



    except (OSError, ValueError):

        abort(404)



    output = io.StringIO()

    writer = csv.writer(output)



    writer.writerow([

        "Rank",

        "Compound",

        "PubChem CID",

        "Molecular Formula",

        "Molecular Weight",

        "XLogP",

        "H-Bond Donors",

        "H-Bond Acceptors",

        "Lipinski Violations",

        "Lipinski Assessment",

        "Best Vina Affinity (kcal/mol)",

        "Docked Protein",

        "Potential Hydrogen Bonds",

        "Hydrophobic Contacts",

        "Potential Salt Bridges",

        "Halogen Contacts",

        "Metal Coordination Contacts",

        "Other Close Contacts"

    ])



    for candidate in report_data.get("candidates", []):



        interactions = candidate.get("interactions") or {}

        counts = interactions.get("counts") or {}



        writer.writerow([

            candidate.get("rank"),

            candidate.get("name"),

            candidate.get("cid"),

            candidate.get("formula"),

            candidate.get("weight"),

            candidate.get("xlogp"),

            candidate.get("donors"),

            candidate.get("acceptors"),

            candidate.get("violations"),

            candidate.get("assessment"),

            candidate.get("best_affinity"),

            candidate.get("docking_protein"),

            counts.get("hydrogen_bond", 0),

            counts.get("hydrophobic", 0),

            counts.get("salt_bridge", 0),

            counts.get("halogen_contact", 0),

            counts.get("metal_coordination", 0),

            counts.get("other", 0)

        ])



    response = Response(

        output.getvalue(),

        mimetype="text/csv"

    )



    response.headers["Content-Disposition"] = (

        f"attachment; filename=DockHub_Report_{report_id[:8]}.csv"

    )



    return response





# ---------------------------------------------------------

# RUN APPLICATION

# ---------------------------------------------------------





# ---------------------------------------------------------
# DOCKING PDF REPORT
# ---------------------------------------------------------


@app.route("/docking/report/<job_id>")
def download_docking_report(job_id):

    if not re.fullmatch(r"[A-Za-z0-9_-]{1,80}", job_id):
        abort(404)

    result_files = list(
        DOCKING_RESULTS_DIR.glob(
            f"dockhub_{job_id}_*/result.json"
        )
    )

    if not result_files:
        abort(404)

    try:
        result = json.loads(
            result_files[0].read_text(encoding="utf-8")
        )
    except (OSError, ValueError):
        abort(404)

    if not isinstance(result, dict):
        abort(404)

    # -----------------------------------------------------
    # THEME
    # -----------------------------------------------------

    navy = colors.HexColor("#102438")
    teal = colors.HexColor("#16A99A")
    pale_teal = colors.HexColor("#E8F6F4")
    light_bg = colors.HexColor("#F3F6F8")
    border_color = colors.HexColor("#DCE5EA")
    text_color = colors.HexColor("#34495A")
    muted = colors.HexColor("#718392")
    white = colors.white

    buffer = io.BytesIO()

    doc = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=18 * mm,
        leftMargin=18 * mm,
        topMargin=22 * mm,
        bottomMargin=20 * mm,
        title="DockHub Molecular Docking Report",
        author="DockHub",
        subject="Protein-Ligand Molecular Docking Analysis"
    )

    # -----------------------------------------------------
    # STYLES
    # -----------------------------------------------------

    styles = getSampleStyleSheet()

    styles.add(ParagraphStyle(
        name="CoverBrand",
        fontName="Helvetica-Bold",
        fontSize=34,
        leading=40,
        textColor=navy,
        spaceAfter=8
    ))

    styles.add(ParagraphStyle(
        name="CoverSubtitle",
        fontName="Helvetica",
        fontSize=15,
        leading=22,
        textColor=muted,
        spaceAfter=18
    ))

    styles.add(ParagraphStyle(
        name="SectionHeading",
        fontName="Helvetica-Bold",
        fontSize=13,
        leading=17,
        textColor=navy,
        spaceBefore=12,
        spaceAfter=8,
        keepWithNext=True
    ))

    styles.add(ParagraphStyle(
        name="SmallText",
        fontName="Helvetica",
        fontSize=8,
        leading=11,
        textColor=muted
    ))

    styles.add(ParagraphStyle(
        name="NormalReport",
        fontName="Helvetica",
        fontSize=9,
        leading=14,
        textColor=text_color,
        spaceAfter=6
    ))

    styles.add(ParagraphStyle(
        name="CellReport",
        fontName="Helvetica",
        fontSize=8,
        leading=11,
        textColor=text_color
    ))

    styles.add(ParagraphStyle(
        name="HeaderCell",
        fontName="Helvetica-Bold",
        fontSize=8,
        leading=11,
        textColor=white
    ))

    styles.add(ParagraphStyle(
        name="MetricValue",
        fontName="Helvetica-Bold",
        fontSize=21,
        leading=26,
        textColor=teal
    ))

    styles.add(ParagraphStyle(
        name="MetricLabel",
        fontName="Helvetica-Bold",
        fontSize=8,
        leading=11,
        textColor=muted
    ))

    story = []

    # -----------------------------------------------------
    # HELPERS
    # -----------------------------------------------------

    def safe(value):
        if value is None or value == "":
            value = "Not available"

        return escape(str(value))

    def paragraph(value):
        return Paragraph(safe(value), styles["CellReport"])

    def add_heading(title, description=None):

        story.append(Paragraph(
            safe(title),
            styles["SectionHeading"]
        ))

        if description:
            story.append(Paragraph(
                safe(description),
                styles["NormalReport"]
            ))

    def add_table(title, rows, widths=None):

        if not rows or len(rows) < 2:
            return

        add_heading(title)

        formatted = []

        for index, row in enumerate(rows):

            if index == 0:
                formatted.append([
                    Paragraph(
                        safe(item),
                        styles["HeaderCell"]
                    )
                    for item in row
                ])
            else:
                formatted.append([
                    paragraph(item)
                    for item in row
                ])

        if widths is None:
            available = A4[0] - 36 * mm
            widths = [
                available / len(rows[0])
                for _ in rows[0]
            ]

        table = Table(
            formatted,
            colWidths=widths,
            repeatRows=1,
            hAlign="LEFT"
        )

        table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), navy),

            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [
                white,
                light_bg
            ]),

            ("GRID", (0, 0), (-1, -1), 0.35, border_color),

            ("VALIGN", (0, 0), (-1, -1), "TOP"),

            ("LEFTPADDING", (0, 0), (-1, -1), 8),
            ("RIGHTPADDING", (0, 0), (-1, -1), 8),

            ("TOPPADDING", (0, 0), (-1, -1), 7),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 7),
        ]))

        story.append(table)
        story.append(Spacer(1, 8))

    def metric_card(label, value):

        return [
            Paragraph(
                safe(label).upper(),
                styles["MetricLabel"]
            ),
            Spacer(1, 4),
            Paragraph(
                safe(value),
                styles["MetricValue"]
            )
        ]

    def add_chart(title, labels, values, y_label):

        valid = []

        for label, value in zip(labels, values):

            try:
                numeric = float(value)

                if math.isfinite(numeric):
                    valid.append((str(label), numeric))

            except (TypeError, ValueError):
                continue

        if not valid:
            return

        add_heading(title)

        drawing = Drawing(460, 220)

        chart = VerticalBarChart()

        chart.x = 42
        chart.y = 42
        chart.width = 385
        chart.height = 145

        chart.data = [[item[1] for item in valid]]

        chart.categoryAxis.categoryNames = [
            item[0] for item in valid
        ]

        chart.categoryAxis.labels.fontName = "Helvetica"
        chart.categoryAxis.labels.fontSize = 7
        chart.categoryAxis.labels.angle = 0
        chart.categoryAxis.labels.boxAnchor = "n"

        chart.valueAxis.labels.fontName = "Helvetica"
        chart.valueAxis.labels.fontSize = 7

        chart.valueAxis.valueMin = 0
        chart.valueAxis.valueMax = max(
            1,
            max(item[1] for item in valid) * 1.2
        )

        chart.valueAxis.valueStep = max(
            1,
            chart.valueAxis.valueMax / 5
        )

        chart.bars[0].fillColor = teal
        chart.bars[0].strokeColor = teal

        chart.valueAxis.strokeColor = border_color
        chart.categoryAxis.strokeColor = border_color

        drawing.add(chart)
        story.append(drawing)

        story.append(Paragraph(
            safe(y_label),
            styles["SmallText"]
        ))

        story.append(Spacer(1, 10))

    # -----------------------------------------------------
    # DATA
    # -----------------------------------------------------

    protein_title = result.get(
        "protein_title", "Not available"
    )

    pdb_id = result.get("pdb_id", "Not available")

    compound = result.get(
        "compound", "Not available"
    )

    cid = result.get("cid", "Not available")

    best_affinity = result.get("best_affinity")

    affinities = result.get("affinities", [])

    if not isinstance(affinities, list):
        affinities = []

    pocket = result.get("pocket", {})

    if not isinstance(pocket, dict):
        pocket = {}

    box = result.get("box", {})

    if not isinstance(box, dict):
        box = {}

    interactions = result.get("interactions", {})

    if not isinstance(interactions, dict):
        interactions = {}

    counts = interactions.get("counts", {})

    if not isinstance(counts, dict):
        counts = {}

    residues = interactions.get(
        "residue_contacts", []
    )

    if not isinstance(residues, list):
        residues = []

    total_contacts = interactions.get(
        "total_contacts", 0
    )

    # -----------------------------------------------------
    # PAGE 1: COVER
    # -----------------------------------------------------

    story.append(Spacer(1, 35 * mm))

    story.append(Paragraph(
        "DockHub",
        styles["CoverBrand"]
    ))

    story.append(Paragraph(
        "MOLECULAR DOCKING<br/>"
        "RESEARCH REPORT",
        styles["CoverSubtitle"]
    ))

    story.append(Spacer(1, 8 * mm))

    story.append(Table(
        [[""]],
        colWidths=[170 * mm],
        rowHeights=[2],
        style=TableStyle([
            ("BACKGROUND", (0, 0), (-1, -1), teal)
        ])
    ))

    story.append(Spacer(1, 15 * mm))

    story.append(Paragraph(
        "PROTEIN TARGET",
        styles["MetricLabel"]
    ))

    story.append(Spacer(1, 4))

    story.append(Paragraph(
        safe(protein_title),
        styles["Heading2"]
    ))

    story.append(Paragraph(
        "PDB ID: " + safe(pdb_id),
        styles["NormalReport"]
    ))

    story.append(Spacer(1, 12 * mm))

    story.append(Paragraph(
        "LIGAND / COMPOUND",
        styles["MetricLabel"]
    ))

    story.append(Spacer(1, 4))

    story.append(Paragraph(
        safe(compound),
        styles["Heading2"]
    ))

    story.append(Paragraph(
        "PubChem CID: " + safe(cid),
        styles["NormalReport"]
    ))

    story.append(Spacer(1, 15 * mm))

    cover_affinity = (
        f"{float(best_affinity):.3f} kcal/mol"
        if isinstance(best_affinity, (int, float))
        else safe(best_affinity)
    )

    cover_card = Table(
        [[
            Paragraph(
                "BEST BINDING AFFINITY",
                styles["MetricLabel"]
            ),
            Paragraph(
                safe(cover_affinity),
                styles["MetricValue"]
            )
        ]],
        colWidths=[85 * mm, 85 * mm]
    )

    cover_card.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), pale_teal),
        ("BOX", (0, 0), (-1, -1), 0.7, teal),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), 12),
        ("RIGHTPADDING", (0, 0), (-1, -1), 12),
        ("TOPPADDING", (0, 0), (-1, -1), 14),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 14)
    ]))

    story.append(cover_card)

    story.append(Spacer(1, 18 * mm))

    story.append(Paragraph(
        "REPORT INFORMATION",
        styles["MetricLabel"]
    ))

    story.append(Spacer(1, 6))

    story.append(Paragraph(
        "Report ID: " + safe(result.get("job_id", job_id)),
        styles["NormalReport"]
    ))

    story.append(Paragraph(
        "Generated: " + safe(result.get("created_at")),
        styles["NormalReport"]
    ))

    story.append(Spacer(1, 10 * mm))

    story.append(Paragraph(
        "Prepared using DockHub Molecular Docking Platform",
        styles["SmallText"]
    ))

    # -----------------------------------------------------
    # PAGE 2: EXECUTIVE SUMMARY
    # -----------------------------------------------------

    story.append(PageBreak())

    add_heading(
        "01 | Executive Summary",
        "Overview of the protein-ligand docking experiment."
    )

    score_text = (
        f"{float(best_affinity):.3f}"
        if isinstance(best_affinity, (int, float))
        else "N/A"
    )

    summary_cards = Table(
        [[
            metric_card("Best Affinity", score_text),
            metric_card("Docking Poses", len(affinities)),
            metric_card("Total Contacts", total_contacts)
        ]],
        colWidths=[56.7 * mm] * 3
    )

    summary_cards.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), light_bg),
        ("BOX", (0, 0), (-1, -1), 0.5, border_color),
        ("INNERGRID", (0, 0), (-1, -1), 0.5, border_color),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), 10),
        ("RIGHTPADDING", (0, 0), (-1, -1), 10),
        ("TOPPADDING", (0, 0), (-1, -1), 12),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 12)
    ]))

    story.append(summary_cards)
    story.append(Spacer(1, 12))

    add_table("Experiment Overview", [
        ["Parameter", "Value"],
        ["Protein", protein_title],
        ["PDB ID", pdb_id],
        ["Compound", compound],
        ["PubChem CID", cid],
        ["Best Affinity (kcal/mol)", best_affinity],
        ["Experiment Date", result.get("created_at")]
    ], [65 * mm, 105 * mm])

    story.append(Paragraph(
        "Interpretation note: A more negative Vina score indicates "
        "a more favourable predicted docking score within the "
        "computational scoring model. It is not a measured binding "
        "energy or proof of biological activity.",
        styles["NormalReport"]
    ))

    # -----------------------------------------------------
    # PAGE 3: DOCKING POSES
    # -----------------------------------------------------

    if affinities:

        story.append(PageBreak())

        add_heading(
            "02 | Docking Pose Analysis",
            "Comparison of the binding scores returned by AutoDock Vina."
        )

        pose_rows = [[
            "Mode",
            "Affinity (kcal/mol)"
        ]]

        chart_labels = []
        chart_values = []

        for item in affinities:

            if not isinstance(item, dict):
                continue

            mode = item.get("mode", "N/A")
            affinity = item.get("affinity", "N/A")

            pose_rows.append([
                mode,
                affinity
            ])

            try:
                chart_labels.append(f"Mode {mode}")
                chart_values.append(abs(float(affinity)))
            except (ValueError, TypeError):
                pass

        add_chart(
            "Pose Score Comparison",
            chart_labels,
            chart_values,
            "Absolute magnitude of the Vina affinity score (kcal/mol)."
        )

        add_table(
            "Docking Pose Results",
            pose_rows,
            [60 * mm, 110 * mm]
        )

        story.append(Paragraph(
            "The pose scores are computational ranking values. "
            "They should be considered alongside structural inspection "
            "and experimental evidence.",
            styles["NormalReport"]
        ))

    # -----------------------------------------------------
    # PAGE 4: BINDING SITE
    # -----------------------------------------------------

    if pocket or box:

        story.append(PageBreak())

        add_heading(
            "03 | Binding Site Characterization",
            "Details of the region used to define the docking search space."
        )

        if pocket:

            add_table("Binding Site Information", [
                ["Parameter", "Value"],
                ["Detection Method", pocket.get("method")],
                ["Description", pocket.get("description")],
                ["Co-crystallized Ligand", pocket.get("ligand_name")],
                ["Chain", pocket.get("chain")],
                ["Residue Number", pocket.get("residue_number")],
                ["Atom Count", pocket.get("atom_count")]
            ], [65 * mm, 105 * mm])

        if box:

            add_table("Docking Search Box", [
                ["Parameter", "Value (Å)"],
                ["Center X", box.get("center_x")],
                ["Center Y", box.get("center_y")],
                ["Center Z", box.get("center_z")],
                ["Size X", box.get("size_x")],
                ["Size Y", box.get("size_y")],
                ["Size Z", box.get("size_z")]
            ], [65 * mm, 105 * mm])

    # -----------------------------------------------------
    # PAGE 5: INTERACTION ANALYSIS
    # -----------------------------------------------------

    if counts or residues:

        story.append(PageBreak())

        add_heading(
            "04 | Protein-Ligand Interaction Analysis",
            "Approximate geometric contacts between the docked ligand "
            "and protein atoms."
        )

        interaction_rows = [[
            "Interaction Type",
            "Contact Count"
        ]]

        chart_labels = []
        chart_values = []

        for key, value in counts.items():

            label = key.replace("_", " ").title()

            interaction_rows.append([
                label,
                value
            ])

            try:
                numeric = int(value)

                if numeric > 0:
                    chart_labels.append(label)
                    chart_values.append(numeric)

            except (ValueError, TypeError):
                pass

        interaction_rows.append([
            "Total Contacts",
            total_contacts
        ])

        add_chart(
            "Interaction Distribution",
            chart_labels,
            chart_values,
            "Number of classified atom-pair contacts."
        )

        add_table(
            "Interaction Summary",
            interaction_rows,
            [105 * mm, 65 * mm]
        )

        add_table("Analysis Statistics", [
            ["Parameter", "Value"],
            [
                "Protein Heavy Atoms",
                interactions.get("protein_atom_count")
            ],
            [
                "Ligand Heavy Atoms",
                interactions.get("ligand_atom_count")
            ],
            ["Total Contacts", total_contacts]
        ], [105 * mm, 65 * mm])

    # -----------------------------------------------------
    # PAGE 6 ONWARDS: RESIDUE CONTACTS
    # -----------------------------------------------------

    if residues:

        story.append(PageBreak())

        add_heading(
            "05 | Residue-Level Contact Analysis",
            "Protein residues with classified contacts to the docked ligand, "
            "ordered by minimum observed distance."
        )

        residue_rows = [[
            "Residue",
            "Chain",
            "Number",
            "Distance (Å)",
            "Interaction",
            "Contacts"
        ]]

        for item in residues:

            if not isinstance(item, dict):
                continue

            residue_rows.append([
                item.get("residue"),
                item.get("chain"),
                item.get("residue_number"),
                item.get("distance"),
                item.get("interaction_label", ", ".join(
                    item.get("types", [])
                )),
                item.get("contact_count")
            ])

        if len(residue_rows) > 1:

            formatted = []

            for index, row in enumerate(residue_rows):

                if index == 0:
                    formatted.append([
                        Paragraph(
                            safe(value),
                            styles["HeaderCell"]
                        )
                        for value in row
                    ])
                else:
                    formatted.append([
                        paragraph(value)
                        for value in row
                    ])

            residue_table = Table(
                formatted,
                colWidths=[
                    25 * mm,
                    15 * mm,
                    23 * mm,
                    25 * mm,
                    52 * mm,
                    30 * mm
                ],
                repeatRows=1,
                hAlign="LEFT"
            )

            residue_table.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), navy),

                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [
                    white,
                    light_bg
                ]),

                ("GRID", (0, 0), (-1, -1), 0.35, border_color),

                ("VALIGN", (0, 0), (-1, -1), "TOP"),

                ("LEFTPADDING", (0, 0), (-1, -1), 5),
                ("RIGHTPADDING", (0, 0), (-1, -1), 5),

                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6)
            ]))

            story.append(residue_table)

    # -----------------------------------------------------
    # FINAL SECTION: SCIENTIFIC NOTES
    # -----------------------------------------------------

    story.append(Spacer(1, 15))

    add_heading("Scientific Interpretation and Limitations")

    story.append(Paragraph(
        "This report summarizes computational molecular docking "
        "results generated using AutoDock Vina. Binding affinity "
        "scores are predictions produced by a scoring function and "
        "must not be interpreted as experimentally measured binding "
        "free energies.",
        styles["NormalReport"]
    ))

    story.append(Paragraph(
        "Interaction categories in this report are based on "
        "heavy-atom distances and atom-type heuristics. They represent "
        "potential contacts rather than experimentally confirmed "
        "hydrogen bonds, salt bridges, hydrophobic interactions, "
        "or metal coordination. Directionality, protonation states, "
        "solvent effects and molecular dynamics are not fully "
        "evaluated by this contact analysis.",
        styles["NormalReport"]
    ))

    story.append(Paragraph(
        "Docking predictions should be followed by appropriate "
        "structural assessment and experimental validation before "
        "biological or therapeutic conclusions are drawn.",
        styles["NormalReport"]
    ))

    # -----------------------------------------------------
    # PAGE HEADER AND FOOTER
    # -----------------------------------------------------

    def draw_page(canvas, document):

        canvas.saveState()

        page_width, page_height = A4

        # Top branding strip
        canvas.setFillColor(navy)

        canvas.rect(
            0,
            page_height - 8 * mm,
            page_width,
            8 * mm,
            fill=1,
            stroke=0
        )

        canvas.setFillColor(teal)

        canvas.rect(
            0,
            page_height - 8 * mm,
            5 * mm,
            8 * mm,
            fill=1,
            stroke=0
        )

        # Header text
        canvas.setFillColor(white)
        canvas.setFont("Helvetica-Bold", 8)

        canvas.drawString(
            18 * mm,
            page_height - 5.5 * mm,
            "DOCKHUB"
        )

        canvas.setFont("Helvetica", 7)

        canvas.drawRightString(
            page_width - 18 * mm,
            page_height - 5.5 * mm,
            "MOLECULAR DOCKING REPORT"
        )

        # Footer
        canvas.setStrokeColor(border_color)

        canvas.line(
            18 * mm,
            14 * mm,
            page_width - 18 * mm,
            14 * mm
        )

        canvas.setFont("Helvetica", 7)
        canvas.setFillColor(muted)

        canvas.drawString(
            18 * mm,
            9 * mm,
            "DockHub | Computational Research Report"
        )

        canvas.drawRightString(
            page_width - 18 * mm,
            9 * mm,
            f"Page {document.page}"
        )

        canvas.restoreState()

    # -----------------------------------------------------
    # GENERATE PDF
    # -----------------------------------------------------

    try:

        doc.build(
            story,
            onFirstPage=draw_page,
            onLaterPages=draw_page
        )

    except Exception as e:

        print("PDF generation error:", e)
        raise

    buffer.seek(0)

    return Response(
        buffer.getvalue(),
        mimetype="application/pdf",
        headers={
            "Content-Disposition":
                f'attachment; filename="DockHub_Research_Report_{job_id}.pdf"'
        }
    )

if __name__ == "__main__":

    app.run(

        host="127.0.0.1",

        port=5001,

        debug=True

    )
