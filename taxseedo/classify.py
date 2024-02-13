"""Module for classifying sequences"""

import os
import json
from Bio import SeqIO
from taxseedo.plot import Plot
from taxseedo.tools import write_csv, create_dir, check_outfpath

from taxseedo import __version__


class Classify:
    """Class for classifying sequences"""
    def __init__(self):
        self.taxseedo_data = os.path.join(os.environ["TAXSEEDODB_DATA_PATH"], "data")
        self.bact_uniq_gen_seeds = os.path.join(
            self.taxseedo_data, "db/uniq/bact_uniq_gen_seeds.json"
        )
        self.bact_uniq_spe_seeds = os.path.join(
            self.taxseedo_data, "db/uniq/bact_uniq_spe_seeds.json"
        )
        self.bact_uniq_str_seeds = os.path.join(
            self.taxseedo_data, "db/uniq/bact_uniq_str_seeds.json"
        )
        self.fung_uniq_gen_seeds = os.path.join(
            self.taxseedo_data, "db/uniq/fung_uniq_gen_seeds.json"
        )
        self.fung_uniq_spe_seeds = os.path.join(
            self.taxseedo_data, "db/uniq/fung_uniq_spe_seeds.json"
        )
        self.fung_uniq_str_seeds = os.path.join(
            self.taxseedo_data, "db/uniq/fung_uniq_str_seeds.json"
        )
        self.seed_props = os.path.join(self.taxseedo_data, "db/props/seed_props.json")
        self.uniq_seed_counts = os.path.join(
            self.taxseedo_data, "db/counts/uniq_seed_counts.json"
        )
        self.taxid_name = os.path.join(self.taxseedo_data, "db/taxids/taxid_name.json")

    def normalise(
        self, hits_dict, rank, seed_props_fpath, uniq_counts_fpath, taxid_name_fpath
    ):
        """Normalise hits"""
        norm_sort_hits_dict = {}
        with open(seed_props_fpath, "r", encoding="utf-8") as fin, \
            open(uniq_counts_fpath, "r", encoding="utf-8") as fin2, \
            open(taxid_name_fpath, "r", encoding="utf-8") as fin3:
            seed_props_dict = json.load(fin)  # load/open seed proportion dictionary
            uniq_counts_dict = json.load(fin2)  # load/open unique seed count dictionary
            taxid_name_dict = json.load(fin3)  # load/open taxid name dictionary
            for desc in hits_dict:
                norm_sort_hits_dict[desc] = {}
                for kingdom in hits_dict[desc]:
                    norm_sort_hits_dict[desc][kingdom] = {}
                    for taxid, count in sorted(
                        hits_dict[desc][kingdom].items(),
                        key=lambda item: item[1],
                        reverse=True,
                    ):  # sort normalised hit counts
                        if isinstance(taxid, int) and count > 50:
                            species_name = taxid_name_dict[kingdom][rank][str(taxid)]
                            # normalise by multiply counts by inverse of
                            # unique seeds proportion of total seeds
                            norm_count = round(
                                count
                                / float(seed_props_dict[kingdom][rank][str(taxid)]),
                                1,
                            )
                            uniq_seed_perc = round(
                                (count / uniq_counts_dict[kingdom][rank][str(taxid)])
                                * 100,
                                4,
                            )
                            uniq_seed_count = uniq_counts_dict[kingdom][rank][
                                str(taxid)
                            ]
                            norm_sort_hits_dict[desc][kingdom][species_name] = [
                                count,
                                norm_count,
                                uniq_seed_perc,
                                uniq_seed_count,
                            ]
                        # else:
                        # norm_sort_hits_dict[desc][kingdom][taxid] = [count, "NA", "NA", "NA"]
        return norm_sort_hits_dict

    def search_seeds(self, query_seed_dict, kingdoms, rank, **kwargs):
        """Search seeds via database"""
        hits_dict = {}
        for desc in query_seed_dict:
            hits_dict[desc] = {}
            for kingdom in kingdoms:
                hits_dict[desc][kingdom] = {"Unclassified": 0}
                uniq_seeds_fpath = kwargs[kingdom][rank]
                with open(uniq_seeds_fpath, "r", encoding="utf-8") as fin:
                    uniq_seeds_dict = json.load(fin)  # load/open unique seed dictionary
                    for query_seed in query_seed_dict[desc]:
                        if (
                            query_seed not in uniq_seeds_dict
                        ):  # search query seeds against unique database
                            hits_dict[desc][kingdom]["Unclassified"] += 1
                        else:
                            taxid_hit = int(
                                uniq_seeds_dict[query_seed]
                            )  # cache hit species
                            if taxid_hit in hits_dict[desc][kingdom]:
                                hits_dict[desc][kingdom][
                                    taxid_hit
                                ] += 1  # add count if hit already in the dictionary
                            else:
                                hits_dict[desc][kingdom][
                                    taxid_hit
                                ] = 1  # add hit to hit dictionary
        return hits_dict

    def parse_query(self, query, file_format, contig_analysis):
        """Parse query and extract seeds"""
        query_seed_dict = {}
        for query_fpath in query:  # iterate through query read files
            for fin_format in file_format:
                fasta = fin_format == "fasta"
                desc = os.path.splitext(os.path.basename(query_fpath))[0]
                try:
                    for record in SeqIO.parse(query_fpath, fin_format):
                        if contig_analysis and fasta:
                            desc = str(record.description)
                        query_seeds = [
                            seq[position + 3 : position + 27]
                            for seq in [
                                str(record.seq),
                                str(record.seq.reverse_complement()),
                            ]
                            for position in range(0, len(seq) - 26)
                            if seq[position : position + 3] == "ATG"
                        ]
                        if desc in query_seed_dict:
                            seed_extend(query_seeds)
                        else:
                            query_seed_dict[desc] = query_seeds
                            seed_extend = query_seed_dict[desc].extend
                except ValueError:
                    print(f"Fasta file format used for {query_fpath}")
        return query_seed_dict

    def run(
        self,
        queries,
        file_format,
        contig,
        kingdom,
        rank,
        metagenomic,
        predict,
        output_fpaths,
    ):
        """Run classification"""
        plot = Plot()
        for index, query in enumerate(queries):
            query_seed_dict = self.parse_query(query, file_format, contig)
            hits_dict = self.search_seeds(
                query_seed_dict,
                kingdom,
                rank,
                bacteria={
                    "genus": self.bact_uniq_gen_seeds,
                    "species": self.bact_uniq_spe_seeds,
                    "strain": self.bact_uniq_str_seeds,
                },
                fungi={
                    "genus": self.fung_uniq_gen_seeds,
                    "species": self.fung_uniq_spe_seeds,
                    "strain": self.fung_uniq_str_seeds,
                },
            )
            norm_sort_hits_dict = self.normalise(
                hits_dict, rank, self.seed_props, self.uniq_seed_counts, self.taxid_name
            )
            checked_outfpath = check_outfpath(output_fpaths[index : index + len(query)])
            create_dir(checked_outfpath)
            write_csv(
                norm_sort_hits_dict,
                checked_outfpath,
                rank.title(),
                contig,
                len(query) == 2,
            )
            plot.donut_chart(
                norm_sort_hits_dict,
                output_fpaths[index : index + len(query) + 1],
                rank.title(),
                contig,
                predict,
                bacteria="Oranges",
                fungi="Blues",
            )
            if metagenomic:
                plot.bubble_plot(checked_outfpath)
