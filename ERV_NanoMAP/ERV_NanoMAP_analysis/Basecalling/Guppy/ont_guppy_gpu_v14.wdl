# ont_guppy_gpu Terra workflow v14
# by Kevin Dong
# For basecalling of R9.4.1 flowcell ONT sequencing data with Guppy
# Input parameters:
#	fast5_tar = [EXPERIMENT_NAME].fast5.tar.gz
#	basecall_ref = "dna_r9.4.1_450bps_sup.cfg"
#	dockerImage = "quay.io/kdong2395/guppy-gpu:v6.3.8"

workflow ont_guppy_gpu {

  	File fast5_tar
  	String basecall_ref
    String dockerImage
  	Int disksize = 375
  
	call basecall {
  	input:
    	fast5_tar = fast5_tar,
        basecall_ref = basecall_ref,
        dockerImage = dockerImage,
        disksize=disksize
    }
	output {
    	File output_bases = basecall.output_bases
    }
}    
        
task basecall { 
	String basecall_ref
    File fast5_tar
    String dockerImage
    Int disksize
    
    command {
        set -o errexit
        set -o nounset
        set -o pipefail

        tar -xzvf ${fast5_tar}
        guppy_basecaller -i fast5 -s output_bases -c ${basecall_ref} -x "cuda:0" --num_callers 14 --gpu_runners_per_device 8 --compress_fastq
        tar -czvf output_bases.tar.gz output_bases
  	}
  
  	runtime {
      continueOnReturnCode: false
      docker: dockerImage
      disks: "local-disk ${disksize} LOCAL"
      bootDiskSizeGb: 25
      gpuType: "nvidia-tesla-p100"
      gpuCount: 1
      memory: "64GB"
      cpu: 16
      zones: "us-central1-c"
  	}
	output {
      File output_bases = "output_bases.tar.gz"
  	}
}
