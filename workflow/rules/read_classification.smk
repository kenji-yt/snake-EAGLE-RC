rule install_eagle:
    output:
        eagle_bin=directory("results/eagle_rc/eagle_installation"),
    log:
        "results/logs/eagle_rc/build_eagle.log",
    benchmark:
        "results/benchmarks/install_eagle/install_eagle.tsv",
    params:
        eagle_install_dir="results/eagle_rc/eagle_installation",
        htslib_install_dir="results/eagle_rc/eagle_installation/htslib",
        eagle_version=EAGLE_VERSION,
        htslib_version=HTSLIB_VERSION,
    conda:
        "../envs/build_eagle.yaml"
    shell:
        """
        (
        git clone --depth 1 --branch {params.eagle_version} https://github.com/tony-kuo/eagle.git {params.eagle_install_dir}
        git clone --recursive --depth 1 --branch {params.htslib_version} https://github.com/samtools/htslib.git {params.htslib_install_dir}
        make -C {params.eagle_install_dir}
        ) > {log} 2>&1
        """

rule make_read_classification_script:
    input:
        unpack(lambda wildcards: get_bams(wildcards.sample)),
        eagle_installation="results/eagle_rc/eagle_installation",
    output:
        "results/eagle_rc/{sample}/classification_script.sh"
    benchmark:
        "results/benchmarks/make_read_classification_script/{sample}.tsv",
    params:
        sample_name="{sample}",
        assemblies=get_renamed_assemblies_dict(PROGENITORS),
        output_prefix="results/eagle_rc/{sample}/tmp_renamed/{sample}_classified",
        output_hexa="results/eagle_rc/{sample}/tmp_renamed/{sample}",
        classification_log="results/logs/eagle_rc/classification/{sample}.log"
    run:
        script_content=make_eagle_command(input, params.assemblies, params, output)
        script_filename = output[0]
        with open(script_filename, "w") as script_file:
            script_file.write(script_content)


rule read_classification:
    input:
        script="results/eagle_rc/{sample}/classification_script.sh",
                # Index the assemblies before classification: otherwise parallel EAGLE-RC jobs each write the .fai at the same time
        fai=ancient(expand("results/renamed_assemblies/{progenitor}/renamed_{progenitor}_assembly.fa.fai", progenitor=PROGENITORS)),
    output:
        "results/logs/eagle_rc/classification/{sample}.log",
    benchmark:
        "results/benchmarks/read_classification/{sample}.tsv",
    params:
        tmp_log="results/logs/eagle_rc/classification/tmp_or_failed_{sample}.log"
    conda:
        "../envs/read_classification.yaml"
    resources:
        mem_mb=lambda wildcards: int(max(get_bam_size(wildcards.sample)*3.5, 100)) # Empirically determined: need for 3.5x memory usage
    threads: 1 
    shell:
        """
        bash {input.script} 2>&1 | tee -a {params.tmp_log}
        status=$?
        if [ $status -eq 0 ]; then # Guarantees rerunning following failure. 
            mv {params.tmp_log} {output}
        fi
        exit $status
        """


rule change_classified_bam_filenames: 
    input:
        log="results/logs/eagle_rc/classification/{sample}.log",
    log:
        "results/logs/eagle_rc/renaming_files/{sample}.log",
    benchmark:
        "results/benchmarks/change_classified_bam_filenames/{sample}.tsv",
    run:
        command=make_rename_command(wildcards.sample)
        shell(command)


rule restore_chromosome_names_classified_bams: 
    input:
        log="results/logs/eagle_rc/renaming_files/{sample}.log",
    log:
        "results/logs/eagle_rc/restoring_chr_names/{sample}.log",
    benchmark:
        "results/benchmarks/restore_chromosome_names_classified_bams/{sample}.tsv",
    conda:
        "../envs/samtools.yaml"
    shell:
        """
        bam_list=$(find results/eagle_rc/{wildcards.sample}/tmp_renamed/ -name {wildcards.sample}*.bam)
        for bam in $bam_list; do
            bad_header=$(echo $bam | sed 's/.bam/_bad_header.sam/')
            good_header=$(echo $bam | sed 's/.bam/_good_header.sam/')
            outbam=$(echo $bam | sed 's|/tmp_renamed||')

            samtools view -H $bam > $bad_header
            sed '/^@SQ/ s/SN:UNQ_.*_NME_/SN:/' $bad_header > $good_header
            samtools reheader $good_header $bam > $outbam
            rm $bam $good_header $bad_header
        done

        rm -rf results/eagle_rc/{wildcards.sample}/tmp_renamed/
        """
