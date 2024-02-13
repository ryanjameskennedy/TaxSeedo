"""Module for utility tools"""

import os
import csv
from taxseedo import __version__


def check_outfpath(output_filepath):
    """Check output filepath"""
    if len(output_filepath) == 1:
        output_filepath = output_filepath[0]
    elif len(output_filepath) == 2:
        output_filepath = output_filepath[0] + os.path.basename(
            output_filepath[1]
        ).replace("taxseedo_results_", "")
    return output_filepath


def write_csv(hits_dict, output_filepath, rank, contig_analysis, paired_end):
    """Write out csv"""
    output_filepath = check_outfpath(output_filepath)
    with open(f"{output_filepath}.csv", "w+", encoding="utf-8") as csvfile:
        fieldnames = [
            "Kingdom",
            rank,
            "Count",
            "Normalised count",
            "Proportion of unique seeds (%)",
            "Total unique seed count",
        ]  # header
        if contig_analysis or paired_end:
            fieldnames = ["Sequence description"] + fieldnames
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for desc in hits_dict:
            for kingdom in hits_dict[desc]:
                for hit, counts in hits_dict[desc][kingdom].items():
                    row_dict = {
                        "Kingdom": kingdom.title(),
                        rank: hit,
                        "Count": counts[0],
                        "Normalised count": counts[1],
                        "Proportion of unique seeds (%)": counts[2],
                        "Total unique seed count": counts[3],
                    }  # write rows to CSV
                    if contig_analysis or paired_end:
                        row_dict["Sequence description"] = desc
                    writer.writerow(row_dict)


def create_dir(out_fpath):
    """Create directoru"""
    path = os.path.dirname(os.path.abspath(out_fpath))
    if not os.path.isdir(path):
        os.makedirs(path)
        print(f"The output folder {path} was created.")


def get_latest_version():
    """Get latest version"""
    try:
        resp = {
            "info": {"version": __version__}
        }  # json.loads(urllib.request.urlopen('https://pypi.org/pypi/taxseedo/json', timeout=3).read().decode('utf-8')) #fix
        return resp["info"]["version"]
    except Exception:
        return None
