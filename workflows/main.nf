 include { XENIUMRANGER_IMPORT-SEGMENTATION } from '../modules/nf-core/xeniumranger/import-segmentation/main'

workflow RUN_XENIUM_RANGER {
	take:
	xxxx
	xxx

	main:
	XENIUMRANGER_IMPORT-SEGMENTATION(xxx, xxx)

	emit:
	XENIUMRANGER_IMPORT-SEGMENTATION
}
