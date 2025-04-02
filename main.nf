include { RUN_XENIUM_RANGER } from './workflows/main'

params.input1=xxx
params.input2=xxx

workflow {
	RUN_XENIUM_RANGER(params.input1, params.input2, ...)
}
