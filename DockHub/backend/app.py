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





def get_program_path(name):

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



        pdb_id = request.form.get(

            "pdb_id", ""

        ).strip().upper()



        if len(pdb_id) != 4 or not pdb_id.isalnum():

            error = "Please enter a valid 4-character PDB ID."



        else:

            try:

                data = get_data(

                    f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

                )



                info = data.get("rcsb_entry_info", {})

                methods = info.get("experimental_method", [])

                resolutions = info.get("resolution_combined", [])



                identifiers = data.get(

                    "rcsb_entry_container_identifiers", {}

                )



                entity_ids = identifiers.get(

                    "polymer_entity_ids", []

                )



                molecular_weight = "Not available"

                amino_acids = "Not available"

                organism = "Not available"

                chain_count = 0



                for index, entity_id in enumerate(entity_ids):



                    entity_data = get_data(

                        "https://data.rcsb.org/rest/v1/core/"

                        f"polymer_entity/{pdb_id}/{entity_id}"

                    )



                    entity_ids_data = entity_data.get(

                        "rcsb_polymer_entity_container_identifiers", {}

                    )



                    chain_count += len(

                        entity_ids_data.get("asym_ids", [])

                    )



                    if index == 0:



                        entity_info = entity_data.get(

                            "rcsb_polymer_entity", {}

                        )



                        entity_poly = entity_data.get(

                            "entity_poly", {}

                        )



                        weight = entity_info.get("formula_weight")



                        if weight is not None:

                            molecular_weight = (

                                f"{float(weight) / 1000:,.2f} kDa"

                            )



                        length = entity_poly.get(

                            "rcsb_sample_sequence_length"

                        )



                        if length is None:

                            sequence = entity_poly.get(

                                "pdbx_seq_one_letter_code_can", ""

                            )



                            length = (

                                len("".join(sequence.split()))

                                if sequence else None

                            )



                        if length is not None:

                            amino_acids = str(length)



                        sources = entity_data.get(

                            "entity_src_gen", []

                        )



                        if not sources:

                            sources = entity_data.get(

                                "entity_src_nat", []

                            )



                        if sources and isinstance(sources, list):

                            organism = sources[0].get(

                                "pdbx_gene_src_scientific_name",

                                sources[0].get(

                                    "pdbx_organism_scientific",

                                    "Not available"

                                )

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

                    "molecular_weight": molecular_weight,

                    "amino_acids": amino_acids,

                    "organism": organism,

                    "chains": (

                        chain_count if chain_count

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



            vina_program = get_program_path("vina")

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

                    "--allow_bad_res"

                ], timeout=180)



                if not receptor_pdbqt.exists():

                    raise RuntimeError(

                        "Receptor preparation failed."

                    )



                docked_pdbqt = job_dir / "docked_poses.pdbqt"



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

        error=error

    )





# ---------------------------------------------------------

# 3D STRUCTURE FILE SERVER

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

            for item in re.split(r"[**\n**,;]+", compounds_text)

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



    return render_template(

        "dashboard.html",

        candidates=candidates,

        errors=errors,

        report_id=report_id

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
        DOCKING_RESULTS_DIR.glob(f"dockhub_{job_id}_*/result.json")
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

    buffer = io.BytesIO()

    doc = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=18 * mm,
        leftMargin=18 * mm,
        topMargin=18 * mm,
        bottomMargin=18 * mm
    )

    styles = getSampleStyleSheet()
    story = []

    def safe(value):
        return escape(
            str(value if value not in (None, "") else "Not available")
        )

    def add_table(title, rows):
        story.append(Paragraph(title, styles["Heading2"]))

        table = Table(rows, colWidths=[70 * mm, 100 * mm])
        table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#123D3A")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
            ("PADDING", (0, 0), (-1, -1), 7),
            ("VALIGN", (0, 0), (-1, -1), "TOP")
        ]))

        story.append(table)
        story.append(Spacer(1, 12))

    story.append(Paragraph("DockHub", styles["Title"]))
    story.append(Paragraph(
        "Molecular Docking Analysis Report",
        styles["Heading2"]
    ))
    story.append(Spacer(1, 15))

    add_table("1. Docking Overview", [
        ["Parameter", "Result"],
        ["Job ID", safe(result.get("job_id", job_id))],
        ["Protein", safe(result.get("protein_title"))],
        ["PDB ID", safe(result.get("pdb_id"))],
        ["Compound", safe(result.get("compound"))],
        ["PubChem CID", safe(result.get("cid"))],
        ["Best Affinity", safe(result.get("best_affinity")) + " kcal/mol"],
        ["Created At", safe(result.get("created_at"))]
    ])

    affinities = result.get("affinities", [])
    if isinstance(affinities, list) and affinities:
        add_table("2. Docking Poses", [
            ["Mode", "Affinity (kcal/mol)"]
        ] + [
            [safe(item.get("mode")), safe(item.get("affinity"))]
            for item in affinities if isinstance(item, dict)
        ])

    pocket = result.get("pocket", {})
    if isinstance(pocket, dict):
        add_table("3. Binding Site", [
            ["Parameter", "Result"],
            ["Method", safe(pocket.get("method"))],
            ["Description", safe(pocket.get("description"))],
            ["Ligand", safe(pocket.get("ligand_name"))],
            ["Chain", safe(pocket.get("chain"))],
            ["Residue", safe(pocket.get("residue_number"))]
        ])

    box = result.get("box", {})
    if isinstance(box, dict):
        add_table("4. Docking Search Box", [
            ["Coordinate", "Value (Å)"],
            ["Center X", safe(box.get("center_x"))],
            ["Center Y", safe(box.get("center_y"))],
            ["Center Z", safe(box.get("center_z"))],
            ["Size X", safe(box.get("size_x"))],
            ["Size Y", safe(box.get("size_y"))],
            ["Size Z", safe(box.get("size_z"))]
        ])

    interactions = result.get("interactions", {})
    if isinstance(interactions, dict):
        counts = interactions.get("counts", {})
        if isinstance(counts, dict):
            add_table("5. Interaction Analysis", [
                ["Interaction", "Contacts"]
            ] + [
                [safe(k.replace("_", " ").title()), safe(v)]
                for k, v in counts.items()
            ] + [
                ["Total Contacts", safe(interactions.get("total_contacts", 0))]
            ])

        residues = interactions.get("residue_contacts", [])
        if isinstance(residues, list) and residues:
            add_table("6. Residue Contacts", [
                ["Residue", "Chain", "Number", "Distance (Å)"],
            ] + [
                [
                    safe(item.get("residue")),
                    safe(item.get("chain")),
                    safe(item.get("residue_number")),
                    safe(item.get("distance"))
                ]
                for item in residues[:35] if isinstance(item, dict)
            ])

    story.append(Spacer(1, 15))
    story.append(Paragraph(
        "Docking scores are computational predictions and require "
        "experimental validation. Interaction classifications are "
        "approximate geometric observations.",
        styles["BodyText"]
    ))

    doc.build(story)
    buffer.seek(0)

    return Response(
        buffer.getvalue(),
        mimetype="application/pdf",
        headers={
            "Content-Disposition":
                f'attachment; filename="DockHub_Report_{job_id}.pdf"'
        }
    )


if __name__ == "__main__":

    app.run(

        host="127.0.0.1",

        port=5001,

        debug=True

    )
