"""Module for plotting outputs"""

import numpy as np
import matplotlib.pyplot as plt
from taxseedo.predict import Predict
from taxseedo.tools import check_outfpath


class Plot:
    """Class for plotting outputs"""
    def bubble_plot(self, output_filepath):
        """Create bubble plot"""
        import pandas as pd
        import seaborn as sns

        output_filepath = check_outfpath(output_filepath)
        hits = pd.read_csv(f"{output_filepath}.csv")
        _, ax = plt.subplots(figsize=(len(set(hits.Kingdom)) + 1, 4.8))
        pal = plt.get_cmap("gnuplot")(np.linspace(0.9, 0.1, len(hits.Species)))
        sns.stripplot(
            x=hits.Kingdom,
            y=hits.Species,
            size=np.log2(hits.Count / (hits.Count.min() - 1)),
            ax=ax,
            jitter=False,
            hue=hits.Species,
            alpha=0.8,
            palette=pal,
        )
        plt.yticks(fontsize=20 / np.log2(len(hits.Species) + 1))
        plt.xticks(fontsize=8)
        ax.get_legend().remove()
        plt.savefig(f"{output_filepath}_bubble_plot.png", dpi=600, bbox_inches="tight")
        plt.close()

    def cbar(self, th_prob, cax):
        """Colour bar"""
        # import numpy as np
        import matplotlib as mpl
        from matplotlib import cm

        # color scheme
        # c_map = cm.get_cmap("viridis")
        c_map = cm.get_cmap("plasma_r")

        # legend
        cbar = mpl.colorbar.ColorbarBase(cax, cmap=c_map, orientation="horizontal")
        cax2 = cax.twiny()

        # color bar specs
        cbar.set_ticks([0, 1])
        cbar.set_ticklabels([0, 1])
        cbar.set_label("Probability")
        cax2.set_xticks([th_prob])
        cax2.set_xticklabels([f"P(TH=TP) = {th_prob}"])
        cax2.set_xlabel("Probability score")

    def get_pct(self, pct, flat_hit_count):
        """Get pct"""
        if pct > 5:
            absolute = round((pct / 100.0) * sum(flat_hit_count))
            perc_abs = f"{pct:.1f}%\n({absolute:d} hits)"
        else:
            perc_abs = ""
        return perc_abs

    def get_plot_char(self, hits_desc_dict, kwcols):
        """Get plot characteristics"""
        hit_counts, id_names, colors, inner_labels = [], [], [], []
        for kingdom in hits_desc_dict:
            if hits_desc_dict[kingdom]:
                # inner_labels.append(kingdom.title())
                color_list = plt.get_cmap(kwcols[kingdom])(
                    np.linspace(0.9, 0.2, len(hits_desc_dict[kingdom]))
                ).tolist()
                id_list = list(hits_desc_dict[kingdom].keys())
                count_list = [count[0] for count in hits_desc_dict[kingdom].values()]
                colors.append(color_list)
                id_names.extend(id_list)
                hit_counts.append(count_list)
        return colors, id_names, hit_counts

    def donut_chart(self, hits_dict, output_fpath, rank, contig, predict, **kwcols):
        """Create donut chart"""
        for index, desc in enumerate(hits_dict):
            colors, id_names, hit_counts = self.get_plot_char(hits_dict[desc], kwcols)
            outer_colors = [color for sublist in colors for color in sublist]
            # inner_colors = [color[0] for color in colors]
            # sum_hit_count = list(map(sum, hit_counts))
            flat_hit_count = [count for sublist in hit_counts for count in sublist]
            if flat_hit_count:
                size = 0.4
                _, (ax, cax) = plt.subplots(
                    2,
                    1,
                    constrained_layout=True,
                    gridspec_kw={"height_ratios": [15, 1]},
                )
                ax.axis("equal")
                outer_wedges, _, autotexts = ax.pie(
                    flat_hit_count,
                    radius=0.9,
                    colors=outer_colors,
                    autopct=lambda pct: self.get_pct(pct, flat_hit_count),
                    pctdistance=0.78,
                    wedgeprops=dict(width=size, edgecolor=None),
                )
                plt.setp(autotexts, size=7, color="w")
                # inner_wedges, _ = ax.pie(sum_hit_count, radius=0.9-size, colors=inner_colors, frame=True, wedgeprops=dict(width=size, edgecolor=None))
                ax.legend(
                    outer_wedges,
                    id_names,
                    title=rank,
                    loc="center left",
                    bbox_to_anchor=(0.8, 0.5),
                )
                # plt.gca().add_artist(outer_legend)
                # ax.legend(inner_wedges, inner_labels, title="Kingdom(s)", loc="center right", bbox_to_anchor=(0.2, 0.5))
                if not contig:
                    output_filepath = output_fpath[index]
                else:
                    if desc not in output_fpath[0]:
                        output_filepath = f"{output_fpath[0]}_{desc}"  # fix
                        print("If:", output_filepath, output_fpath, desc)
                    else:
                        output_filepath = output_fpath[0]  # fix
                        print("Else:", output_filepath, output_fpath, desc)
                if predict:
                    pred = Predict(output_filepath)
                    prob_dict = pred.run()
                    th_prob = prob_dict[1]
                    self.cbar(th_prob, cax)

                plt.savefig(f"{output_filepath}.png", dpi=600, bbox_inches="tight")
                plt.close()
            else:
                print(f"No unique seeds were found in {desc}")
