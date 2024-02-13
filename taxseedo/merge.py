"""Module for merge"""

import os
import pandas as pd


class Merge:
    """Class for merging ani and ddh results"""
    def import_csv(self, dddh_filepath):
        """Import csv file"""
        dddh_df = pd.read_csv(dddh_filepath, header=1)
        dddh_df.columns.values[14] = "G+C difference"
        return dddh_df

    def ncbi_check(
        self,
        ani_score,
        dddh_score,
        query_fname,
        ref_fname,
        query_species,
        ref_species,
        prefix_list,
    ):
        """Check if pair are same species"""
        ncbi_flag = False
        if any(prefix in query_fname for prefix in prefix_list) and any(
            prefix in ref_fname for prefix in prefix_list
        ):
            if ani_score > 96 or dddh_score > 70:
                if query_species != ref_species:
                    ncbi_flag = True
            else:
                if query_species == ref_species:
                    ncbi_flag = True
        return ncbi_flag

    def extract_species_names(self, genome_dir, prefix_list):
        """Extract species names"""
        species_names_dict = {}
        for filename in os.listdir(genome_dir):
            if any(prefix in filename for prefix in prefix_list):
                filepath = os.path.join(genome_dir, filename)
                with open(filepath, "r", encoding="utf-8") as fin:
                    header = fin.readline()
                    species_name = " ".join(header.split(" ")[1:3])
                    species_names_dict[os.path.splitext(filename)[0]] = species_name
            else:
                isolate = os.path.splitext(filename)[0]
                species_names_dict[isolate] = isolate
        return species_names_dict

    def merge_ani_dddh(
        self,
        species_names_dict,
        ani_dict,
        dddh_fpath_list,
        output_filepath,
        prefix_list,
    ):
        """Merge ani and ddh csvs"""
        frames = [self.import_csv(fpath) for fpath in dddh_fpath_list]
        df = pd.concat(frames)
        df = df.reset_index(drop=True)
        df = df.drop_duplicates()
        query_col = list(df["Query genome"])
        ref_col = list(df["Reference genome"])
        dddh_col = list(df["DDH.1"])
        ani_score_list, query_list, ref_list, rel_list, drop_rows = [], [], [], [], []
        for row_num, query_fname in enumerate(query_col):
            ref_fname = ref_col[row_num]
            query_species = species_names_dict[query_fname]
            ref_species = species_names_dict[ref_fname]
            ani_score = float(ani_dict[query_fname][ref_fname])
            dddh_score = float(dddh_col[row_num])
            ncbi_flag = self.ncbi_check(
                ani_score,
                dddh_score,
                query_fname,
                ref_fname,
                query_species,
                ref_species,
                prefix_list,
            )
            if ncbi_flag:
                drop_rows.append(row_num)
                print(
                    f"The pairwise comparison between {query_fname} (species: {query_species}) and {ref_fname} (species: {ref_species}) was removed as a result of their ANI ({ani_score}) and dDDh ({dddh_score})."
                )
            ani_score_list.append(ani_score)
            query_list.append(query_species)
            ref_list.append(ref_species)
            if query_fname == ref_fname:
                rel_list.append("Intraspecific")
            elif not any(prefix in query_fname for prefix in prefix_list) or not any(
                prefix in ref_fname for prefix in prefix_list
            ):
                rel_list.append("Isolate")
            elif query_species == ref_species:
                rel_list.append("Intraspecific")
            elif query_species != ref_species:
                query_genus = query_species.split(" ")[0]
                ref_genus = ref_species.split(" ")[0]
                if query_genus == ref_genus:
                    rel_list.append("Interspecific")
                else:
                    rel_list.append("Intergenus")
        df["ANI"] = ani_score_list
        df["Query genome"] = query_list
        df["Reference genome"] = ref_list
        df["Relationship"] = rel_list
        df.drop(drop_rows, inplace=True)
        df.to_csv(f"{output_filepath}.csv", index=False)

    def extract_info(self, genome_dir, data_dir, output_filepath):
        """Extract info"""
        current_root = None
        dddh_fpath_list = []
        ani_dict = {}
        prefix_list = ["GCA", "GCF"]
        species_names_dict = self.extract_species_names(genome_dir, prefix_list)
        for root, _, files in os.walk(data_dir):
            for filename in files:
                if (
                    current_root != root
                    and current_root != None
                    and current_root != data_dir
                ):
                    self.merge_ani_dddh(
                        species_names_dict,
                        ani_dict,
                        dddh_fpath_list,
                        output_filepath,
                        prefix_list,
                    )
                    dddh_fpath_list = []
                    ani_dict = {}
                current_root = root
                if filename.startswith("ggdc_results_"):
                    dddh_filepath = os.path.join(root, filename)
                    dddh_fpath_list.append(dddh_filepath)
                elif filename.startswith("ani_results_"):
                    ani_filepath = os.path.join(root, filename)
                    with open(ani_filepath, "r", encoding="utf-8") as fin:
                        for ani_line in fin:
                            ani_line = ani_line.rstrip()
                            query = os.path.splitext(
                                os.path.basename(ani_line.split("\t")[0])
                            )[0]
                            reference = os.path.splitext(
                                os.path.basename(ani_line.split("\t")[1])
                            )[0]
                            ani_score = ani_line.split("\t")[2]
                            if query in ani_dict:
                                ani_dict[query][reference] = ani_score
                            else:
                                ani_dict[query] = {reference: ani_score}
        self.merge_ani_dddh(
            species_names_dict, ani_dict, dddh_fpath_list, output_filepath, prefix_list
        )

    def run(self, genome_dir, data_dir, output_file):
        """Run merge"""
        self.extract_info(genome_dir, data_dir, output_file)
