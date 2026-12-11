process DORADO_DOWNLOAD_MODEL {
    tag "${meta.id}"
    label 'gpu'

    container "docker://nanoporetech/dorado:sha9809639e07a927bcc0f584dadd5e59674cf59f3f"

    input:
    tuple val(meta), path(pod5)

    when:
    task.ext.when == null || task.ext.when

    script:

    def args = (task.ext.args ?: '').trim()
    def tokens = args ? args.tokenize() : []

    def valueOpts = [
        '-x', '--device', '--models-directory', '-l', '--read-ids', '-n', '--max-reads',
        '--resume-from', '--min-qscore', '-o', '--output-dir', '--reference', '--bed-file',
        '--mm2-opts', '--modified-bases-models', '--modified-bases-threshold',
        '--modified-bases-batchsize', '--kit-name', '--sample-sheet', '--barcode-arrangement',
        '--barcode-sequences', '--primer-sequences', '--trim', '--poly-a-config',
        '-b', '--batchsize'
    ] as Set

    def baseModel = ''
    def modModels = []
    def modBases  = []

    def state = 'normal'
    tokens.each { tok ->
        if (state == 'skip_next') {
            state = 'normal'
        } else if (state == 'mod_models') {
            modModels.addAll(tok.split(',').findAll { it })
            state = 'normal'
        } else if (state == 'mod_bases' && !tok.startsWith('-')) {
            modBases << tok
        } else {
            state = 'normal'
            if (tok == '--modified-bases-models') {
                state = 'mod_models'
            } else if (tok.startsWith('--modified-bases-models=')) {
                modModels.addAll(tok.substring('--modified-bases-models='.length()).split(',').findAll { it })
            } else if (tok == '--modified-bases') {
                state = 'mod_bases'
            } else if (tok.startsWith('--modified-bases=')) {
                modBases << tok.substring('--modified-bases='.length())
            } else if (tok in valueOpts) {
                state = 'skip_next'
            } else if (!tok.startsWith('-') && !baseModel) {
                baseModel = tok
            }
        }
    }

    def downloadSpecParts = []
    if (baseModel) {
        downloadSpecParts.addAll(baseModel.split(',').findAll { it })
    }
    if (modModels) {
        downloadSpecParts.addAll(modModels)
    } else if (modBases) {
        downloadSpecParts.addAll(modBases)
    }
    def downloadSpec = downloadSpecParts.join(',')
    if (!downloadSpec) {
        error "DORADO_DOWNLOAD_MODEL: no Dorado model specified in ext.args ('${args}')"
    }

    def basecallModelArgs = baseModel
    if (modModels) {
        basecallModelArgs += " --modified-bases-models ${modModels.join(',')}"
    } else if (modBases) {
        basecallModelArgs += " --modified-bases ${modBases.join(' ')}"
    }

    """
    mkdir -p dorado_models
    if dorado download --model "${downloadSpec}" --data ./ --models-directory "\$PWD/dorado_models"; then
        echo "Model download succeeded"
    else
        echo "Direct download failed, falling back to dorado basecaller..."
        dorado basecaller ${basecallModelArgs} --max-reads 1 --models-directory "\$PWD/dorado_models" ./ > test.bam
    fi
    """

    stub:
    """
    mkdir dorado_models
    """

    output:
    path ("dorado_models"), type: 'dir', emit: modelfolder
    tuple val("${task.process}"), val("dorado"), eval("dorado --version 2>&1 | head -n1 | cut -d '-' -f 2 | cut -d '+' -f 1"), topic: versions, emit: versions
}
