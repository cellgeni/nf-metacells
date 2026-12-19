// Requests the Seqera Containers (Wave) build of the scanpy image and prints its name (see docker/README.md):
//   cd docker/wave && nextflow inspect scanpy.nf -concretize
// One script per image: inspect resolves every process of a script, and Wave builds environments with pip packages
// only for authenticated users (TOWER_ACCESS_TOKEN).
process SCANPY_IMAGE {
    conda "${projectDir}/../scanpy/environment.yml"

    script:
    'true'
}

workflow {
    SCANPY_IMAGE()
}
