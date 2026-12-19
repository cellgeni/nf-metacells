// Requests the Seqera Containers (Wave) builds of the conda images and prints their names (see docker/README.md):
//   cd docker/wave && nextflow inspect main.nf -concretize
process SCANPY_IMAGE {
    conda "${projectDir}/../scanpy/environment.yml"

    script:
    'true'
}

process METACELLS_IMAGE {
    conda "${projectDir}/../metacells/environment.yml"

    script:
    'true'
}

workflow {
    SCANPY_IMAGE()
    METACELLS_IMAGE()
}
