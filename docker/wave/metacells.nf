// Requests the Seqera Containers (Wave) build of the metacells image and prints its name (see docker/README.md):
//   cd docker/wave && nextflow inspect metacells.nf -concretize
// One script per image: inspect resolves every process of a script, and Wave builds environments with pip packages
// only for authenticated users (TOWER_ACCESS_TOKEN).
process METACELLS_IMAGE {
    conda "${projectDir}/../metacells/environment.yml"

    script:
    'true'
}

workflow {
    METACELLS_IMAGE()
}
