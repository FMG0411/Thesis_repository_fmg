#!/usr/bin/env python
# Copyright (C) <2015> EMBL-European Bioinformatics Institute

# This program is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as
# published by the Free Software Foundation, either version 3 of
# the License, or (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.

# Neither the institution name nor the name tool_plots
# can be used to endorse or promote products derived from
# this software without prior written permission.
# For written permission, please contact <marco@ebi.ac.uk>.

# Products derived from this software may not be called tool_plots
# nor may tool_plots appear in their names without prior written
# permission of the developers. You should have received a copy
# of the GNU General Public License along with this program.
# If not, see <http://www.gnu.org/licenses/>.

__author__ = "Marco Galardini"
__version__ = '0.1.0'


def get_options():
    import argparse

    # create the top-level parser
    description = "Create plots from tool outputs"
    parser = argparse.ArgumentParser(description=description, prog='tool_plots.py')

    """Basic Parameters in the command line"""
    # First parameter that is passed: the tree file
    parser.add_argument('tree', action='store', help='Newick Tree file', default='accessory_binary_genes.fa.newick')
    # Second parameter that is passed: the gene presence .csv file
    parser.add_argument('spreadsheet', action='store', help='tool gene presence/absence spreadsheet', default='gene_presence_absence.csv')

    """Optional Parameters in the command line"""
    # If used: adds genome names (up to 10 chars) to the nodes of the tree
    parser.add_argument('--labels', action='store_true', default=False, help='Add node labels to the tree (up to 10 chars)')
    # If used: output format
    parser.add_argument('--format', choices=('png', 'tiff', 'pdf', 'svg'), default='png', help='Output format [Default: png]')
    # If used: Skips the metadata in the .csv file (here default 14 cols)
    parser.add_argument('-N', '--skipped-columns', action='store', type=int, default=14, help='First N columns of tool\'s output to exclude [Default: 14]')
    # If used: prints the tool plots version
    parser.add_argument('--version', action='version', version='%(prog)s '+__version__)

    return parser.parse_args()


if __name__ == "__main__":
    options = get_options()

    import matplotlib
    matplotlib.use('Agg')

    import matplotlib.pyplot as plt
    import seaborn as sns

    sns.set_style('white')

    import csv
    import pandas as pd
    import numpy as np
    from Bio import Phylo
    from matplotlib.ticker import ScalarFormatter

    tree = Phylo.read(options.tree, 'newick')

    # Max distance to create better plots
    mdist = max([tree.distance(tree.root, x) for x in tree.get_terminals()])

    # Load tool
    with open(options.spreadsheet, 'r') as file:
        sample = file.read(2500)
        try:
            separator = csv.Sniffer().sniff(sample)
            detected_sep = separator.delimiter
        except csv.Error:
            # defaults to tab separated
            detected_sep = '\t'
    tool = pd.read_csv(options.spreadsheet, low_memory=False, sep=detected_sep)

    # Metadata column dynamic detection
    metadata_columns = {
            "Gene",
            "Non-unique Gene name",
            "Annotation",
            "No. isolates",
            "No. sequences",
            "Avg sequences per isolate",
            "Genome Fragment",
            "Order within Fragment",
            "Accessory Fragment",
            "Accessory Order with Fragment",
            "QC",
            "Min group size nuc", "Max group size nuc", "Avg group size nuc",
            "allele_name",
            "gene_family",
            "consensus_gene_name",
            "consensus_product",
            "threshold",
            "alleles_at_maximum_threshold",
            "number_genomes",
            "average_dose", "min_dose", "max_dose",
            "genomes_containing_fissions", "genomes_containing_duplications",
            "number_fission_loci", "number_duplicated_loci", "no_loci",
            "products",
            "gene_names",
            "min_length(bp)", "max_length(bp)", "average_length(bp)",
            "cluster", "cluster_order"
        }

    # Pirates gene family names
    if 'gene_family' in tool.columns:
        primary_id_col = 'gene_family'
    # Other tools gene family names
    elif 'Gene' in tool.columns:
        primary_id_col = 'Gene'
    else:
        primary_id_col = tool.columns[0]
        print("Gene and consensus_gene_name could not found in tool columns")

    # Count the amount of metadata columns
    metadata_col_counter = 0

    for index, column_name in enumerate(tool.columns):
        clean_column = column_name.replace("'", "").replace('"', '').strip()
        if clean_column not in metadata_columns:
            metadata_col_counter = index
            break

    # Get the metadata column names and print them for debugging
    print(f"Found {metadata_col_counter} metadata columns")

    metadata_columns = []

    for i, col in enumerate(tool.columns):
        if i < metadata_col_counter and col != primary_id_col:
            metadata_columns.append(col)

    print(f"Dropping {len(metadata_columns)}, Metadata columns: {list(metadata_columns)}")

    # Drop the metadata columns
    tool.drop(metadata_columns, axis=1, inplace=True)
    # Set index (group name)
    tool.set_index(primary_id_col, inplace=True)

    # Transform it to a presence/absence matrix (1/0)
    tool.replace('.{2,100}', 1, regex=True, inplace=True)
    tool.replace(np.nan, 0, regex=True, inplace=True)

    # Sort the matrix by the sum of strains presence
    idx = tool.sum(axis=1).sort_values(ascending=False).index
    tool_sorted = tool.loc[idx]


    # Pangenome frequency plot
    # Number of bins on the x axis
    # Sp600: 6 genes per bin, Pa800: 8 genes per bin, Kp1500: 15 genes per bin
    num_bins = 100

    plt.figure(figsize=(10, 6))

    # Plot the histogram
    # Each column represents the number of gene clusters found in a number of genomes
    plt.hist(tool.sum(axis=1), bins=num_bins, histtype="stepfilled", alpha=0.7)

    plt.yscale('symlog', linthresh=500)
    ax = plt.gca()

    # Set y-axis steps via scalar formatting
    ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.yaxis.get_major_formatter().set_scientific(False)
    ax.yaxis.get_major_formatter().set_useOffset(False)

    # Set x-axis formatting and steps
    # ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=4, integer=True))
    # ax.ticklabel_format(style='plain', axis='x')

    plt.grid(axis='y', linestyle='-', alpha=0.2)
    plt.xlabel('No. of genomes')
    plt.ylabel('No. of genes')
    plt.title(f'Pangenome Frequency')

    sns.despine(left=False, bottom=False)
    plt.savefig('pangenome_frequency.%s'%options.format, dpi=300)
    plt.clf()


    # Clean genome names in the csv file to map them to the ones in the tree file and sort according to tip(leaf) labels in the tree
    # Sort the matrix according to tip labels in the tree
    column_list_in_tree_order = []
    column_map = {}

    # 1. Clean csv headers
    for column in tool_sorted.columns:
        clean_name = column.replace('"', '').replace("'", "").replace('.gff', '').replace('_gff', '').strip()
        column_map[clean_name] = column

    # 2. Clean Tree names
    for x in tree.get_terminals():
        tree_name = x.name.replace('"', '').replace("'", "").replace('.gff', '').replace('_gff', '').strip()

        if tree_name in column_map:
            column_list_in_tree_order.append(column_map[tree_name])
        else:
            print(f"Genome '{tree_name}' not found in csv")

    tool_sorted = tool_sorted[column_list_in_tree_order]

    # Plot presence/absence matrix against the tree
    with sns.axes_style('whitegrid'):
        fig = plt.figure(figsize=(25, 15))

        ax1 = plt.subplot2grid((1,40), (0, 10), colspan=30)
        a = ax1.matshow(tool_sorted.T, cmap='Blues', vmin=0, vmax=1, aspect='auto', interpolation='none',)
        ax1.set_yticks([])
        ax1.set_xticks([])
        ax1.axis('off')

        ax = fig.add_subplot(1,2,1)

        # matplotlib v1/2 workaround
        try:
            ax = plt.subplot2grid((1, 40), (0, 0), colspan=10, facecolor='white')
        except AttributeError:
            ax = plt.subplot2grid((1, 40), (0, 0), colspan=10, axisbg='white')

        fig.subplots_adjust(wspace=0, hspace=0)

        ax1.set_title('tool matrix\n(%d gene clusters)'%tool.shape[0])

        # Labelled Tree
        if options.labels:
            fsize = 12 - 0.1*tool.shape[1]
            if fsize < 7:
                fsize = 7
            with plt.rc_context({'font.size': fsize}):
                Phylo.draw(tree, axes=ax,
                        show_confidence=False,
                        label_func=lambda x: str(x)[:10],  # type: ignore
                        xticks=([],), yticks=([],),
                        ylabel=('',), xlabel=('',),
                        xlim=(-mdist*0.1,mdist+mdist*0.45-mdist*tool.shape[1]*0.001),
                        axis=('off',),
                        title=('Tree\n(%d strains)'%tool.shape[1],),
                        do_show=False,
                        )
        # Unlabelled Tree
        else:
            Phylo.draw(tree, axes=ax,
                    show_confidence=False,
                    label_func=lambda x: None,  # type: ignore
                    xticks=([],), yticks=([],),
                    ylabel=('',), xlabel=('',),
                    xlim=(-mdist*0.005, mdist*1.05),
                    axis=('off',),
                    title=('Tree\n(%d strains)'%tool.shape[1],),
                    do_show=False,
                    )
        plt.savefig('pangenome_matrix.%s'%options.format, dpi=300, bbox_inches='tight', pad_inches=0.3)
        plt.clf()


    # Plot the pangenome pie chart
    core     = tool[(tool.sum(axis=1) >= tool.shape[1]*0.99) & (tool.sum(axis=1) <= tool.shape[1]     )].shape[0]
    softcore = tool[(tool.sum(axis=1) >= tool.shape[1]*0.95) & (tool.sum(axis=1) <  tool.shape[1]*0.99)].shape[0]
    shell    = tool[(tool.sum(axis=1) >= tool.shape[1]*0.15) & (tool.sum(axis=1) <  tool.shape[1]*0.95)].shape[0]
    cloud    = tool[tool.sum(axis=1)  < tool.shape[1]*0.15].shape[0]

    isolates = tool.shape[1]
    total = tool.shape[0]

    # Colors
    colors = {
        "core": "#000000",
        "soft_core": "#D55E00",
        "shell": "#009E73",
        "cloud": "#0072B2"
    }

    values = [core, softcore, shell, cloud]
    labels = ["Core", "Soft-core", "Shell", "Cloud"]
    color_list = [colors["core"], colors["soft_core"], colors["shell"], colors["cloud"]]

    # Plot layout (left table, right pie chart)
    fig, (ax_table, ax_pie) = plt.subplots(
        1, 2, figsize=(13, 6),
        gridspec_kw={'width_ratios': [1, 2]}
    )

    # Table content plot
    table_data = [
        ["Core (≥99%)", core, f"{core/total*100:.2f}%"],
        ["Soft-core (95-99%)", softcore, f"{softcore/total*100:.2f}%"],
        ["Shell (15-95%)", shell, f"{shell/total*100:.2f}%"],
        ["Cloud (<15%)", cloud, f"{cloud/total*100:.2f}%"],
        ["Gene cluster count", total, "100%"],
        ["Genome count", isolates, ""]
    ]

    ax_table.axis("off")
    table = ax_table.table(
        cellText=table_data,
        colLabels=["Category", "Count", "Percentage"],
        loc="center"
    )
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1.1, 1.5)

    # Pie chart plot
    def pie_piece_value_format(pct):
        amount_of_type_specific_genes = int(round(pct * total / 100))
        return f"{amount_of_type_specific_genes}"

    wedges, texts, autotexts = ax_pie.pie(
        values,
        labels=labels,
        colors=color_list,
        autopct=pie_piece_value_format,
        startangle=90,
        explode=[0.04, 0.02, 0.01, 0],
        wedgeprops={"edgecolor": "white", "linewidth": 0.8}
    )

    # Sets pie value color to white
    for text in autotexts:
        text.set_color("white")
        text.set_fontweight("bold")

    if isolates == 600:
        fig.suptitle("Pangenome Composition for Sp600", fontsize=14)
    elif isolates == 800:
        fig.suptitle("Pangenome Composition for Pa800", fontsize=14)
    elif isolates == 1500:
        fig.suptitle("Pangenome Composition for Kp1500", fontsize=14)

    plt.tight_layout(w_pad=0.3)
    plt.savefig(f"pangenome_pie.{options.format}", dpi=300, bbox_inches="tight")
    plt.close()
