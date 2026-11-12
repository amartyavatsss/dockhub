
from flask import Flask, render_template, request
import urllib.request
import urllib.error
import json

app = Flask(__name__)


def get_rcsb_data(url):
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "DockHub/1.0"}
    )

    with urllib.request.urlopen(req, timeout=15) as response:
        return json.loads(response.read().decode("utf-8"))


@app.route("/")
def home():
    return render_template("index.html")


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
                # Get main entry information
                url = (
                    "https://data.rcsb.org/rest/v1/core/entry/"
                    + pdb_id
                )

                data = get_rcsb_data(url)

                info = data.get("rcsb_entry_info", {})

                methods = info.get("experimental_method", [])
                resolutions = info.get("resolution_combined", [])

                identifiers = data.get(
                    "rcsb_entry_container_identifiers", {}
                )

                entity_ids = identifiers.get("polymer_entity_ids", [])

                molecular_weight = "Not available"
                amino_acids = "Not available"
                organism = "Not available"
                chain_count = 0

                # Retrieve all polymer entity details
                for index, entity_id in enumerate(entity_ids):

                    entity_url = (
                        "https://data.rcsb.org/rest/v1/core/polymer_entity/"
                        + pdb_id + "/" + str(entity_id)
                    )

                    entity_data = get_rcsb_data(entity_url)

                    entity_ids_data = entity_data.get(
                        "rcsb_polymer_entity_container_identifiers", {}
                    )

                    asym_ids = entity_ids_data.get("asym_ids", [])
                    chain_count += len(asym_ids)

                    # Use first entity for molecular details
                    if index == 0:

                        entity_info = entity_data.get(
                            "rcsb_polymer_entity", {}
                        )

                        entity_poly = entity_data.get("entity_poly", {})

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
                            length = len(
                                "".join(sequence.split())
                            ) if sequence else None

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

                    "title": data.get(
                        "struct", {}
                    ).get("title", "Not available"),

                    "method": (
                        ", ".join(methods)
                        if isinstance(methods, list)
                        else methods
                    ) if methods else "Not available",

                    "resolution": (
                        ", ".join(str(r) for r in resolutions) + " Å"
                        if resolutions else "Not available"
                    ),

                    "molecular_weight": molecular_weight,
                    "amino_acids": amino_acids,
                    "organism": organism,

                    "chains": (
                        chain_count if chain_count > 0
                        else "Not available"
                    )
                }

            except urllib.error.HTTPError as e:

                if e.code == 404:
                    error = "Protein ID not found. Try another PDB ID."
                else:
                    error = f"RCSB server error: {e.code}"

            except Exception as e:

                print("Protein data error:", e)

                error = (
                    "Could not retrieve protein data. "
                    "Check your internet connection."
                )

    return render_template(
        "protein.html",
        protein=protein,
        error=error
    )


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=5001, debug=True)