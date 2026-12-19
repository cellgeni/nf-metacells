// Requests the Seqera Containers (Wave) build of the metaq CPU image and prints its name (see docker/README.md):
//   cd docker/wave && nextflow inspect metaq-cpu.nf -concretize
// One script per image: inspect resolves every process of a script, and Wave builds environments with pip packages
// only for authenticated users (TOWER_ACCESS_TOKEN).
process METAQ_CPU_IMAGE {
    conda "${projectDir}/../metaq-cpu/environment.yml"

    script:
    'true'
}

workflow {
    METAQ_CPU_IMAGE()
}
