// Requests the Seqera Containers (Wave) build of the igraph image and prints its name (see docker/README.md):
//   cd docker/wave && nextflow inspect igraph.nf -concretize
// One script per image: inspect resolves every process of a script, and Wave builds environments with pip packages
// only for authenticated users (TOWER_ACCESS_TOKEN).
process IGRAPH_IMAGE {
    conda "${projectDir}/../igraph/environment.yml"

    script:
    'true'
}

workflow {
    IGRAPH_IMAGE()
}
