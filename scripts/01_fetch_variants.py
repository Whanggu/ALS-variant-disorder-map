"""Step 01. Fetch ClinVar (gnomAD's copy) and gnomAD r4 variants for each gene.

Writes data/raw/gnomad_r4_<GENE>.json (raw GraphQL answer: every gnomAD r4 variant in the
gene region, every ClinVar variant in gnomAD's ClinVar copy, gene constraint, and gnomAD v2
regional missense constraint), and a manifest row for each file.

Missense filtering and the protein annotation on the canonical (MANE Select) transcript happen
in step 02, because gnomAD reports each variant's most severe consequence across all
transcripts, not always the canonical one.
"""
from _common import GENES, RAW, gnomad_query, manifest_add, write_json

GENE_QUERY = """
query ($g: String!) {
  gene(gene_symbol: $g, reference_genome: GRCh38) {
    gene_id gene_version symbol chrom start stop strand
    canonical_transcript_id
    mane_select_transcript { ensembl_id ensembl_version refseq_id refseq_version }
    gnomad_constraint { exp_mis obs_mis oe_mis oe_mis_lower oe_mis_upper mis_z
                        exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper lof_z pLI flags }
    variants(dataset: gnomad_r4) {
      variant_id chrom pos ref alt rsids
      consequence consequence_in_canonical_transcript transcript_id transcript_version hgvsc hgvsp flags
      exome  { ac an af filters homozygote_count }
      genome { ac an af filters homozygote_count }
      joint  { ac an filters homozygote_count }
    }
    clinvar_variants {
      variant_id chrom pos ref alt clinical_significance clinvar_variation_id gold_stars
      review_status major_consequence hgvsc hgvsp transcript_id in_gnomad
    }
  }
}"""

RMC_QUERY = """
query ($g: String!) {
  gene(gene_symbol: $g, reference_genome: GRCh37) {
    gnomad_v2_regional_missense_constraint {
      has_no_rmc_evidence passed_qc
      regions { chrom start stop aa_start aa_stop obs_mis exp_mis obs_exp chisq_diff_null p_value }
    }
  }
}"""


def gql(query: str, gene: str) -> dict:
    # gnomad_query() takes a plain query; inline the variable to keep the helper simple.
    return gnomad_query(query.replace("($g: String!)", "").replace("$g", f'"{gene}"'))


def main() -> None:
    clinvar_release = gnomad_query("{ meta { clinvar_release_date } }")["meta"]["clinvar_release_date"]
    print(f"gnomAD ClinVar copy: release {clinvar_release}")
    for g, info in GENES.items():
        gene = gql(GENE_QUERY, g)["gene"]
        rmc = gql(RMC_QUERY, g)["gene"]["gnomad_v2_regional_missense_constraint"]
        assert gene["canonical_transcript_id"] == info["mane"], (g, gene["canonical_transcript_id"])
        out = {"clinvar_release_date": clinvar_release, "gene": gene, "gnomad_v2_regional_missense_constraint": rmc}
        path = RAW / f"gnomad_r4_{g}.json"
        write_json(path, out)
        manifest_add(path, "gnomAD browser GraphQL API (gnomAD r4 variants; ClinVar copy; constraint; v2 RMC)",
                     f"gnomAD r4; ClinVar {clinvar_release}", "https://gnomad.broadinstitute.org/api",
                     f"{g}: {len(gene['variants'])} gnomAD variants, {len(gene['clinvar_variants'])} ClinVar variants (all consequences)")
        print(f"{g}: {len(gene['variants'])} gnomAD r4 variants, {len(gene['clinvar_variants'])} ClinVar variants")


if __name__ == "__main__":
    main()
