import glob
import os

# 导入配置文件
configfile: "config.yaml"
# 1. 自动发现样本
RAW_DATA_DIR = config["paths"]["raw_data"]
R1_FILES = glob.glob(os.path.join(RAW_DATA_DIR, "*_R1.fq.gz"))
SAMPLES = [os.path.basename(f).replace("_R1.fq.gz", "") for f in R1_FILES]#print(f"--- 成功发现 {len(SAMPLES)} 个样本 ---")
# 2. 最终目标 (Rule All)
# 定义我们最终想要生成的非冗余基因集文件。这是“聚合流程”的最终产物。
rule all:
    input:
        # 基因集
        os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.fna"),
        os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.faa"),
        # 丰度谱
        os.path.join(config["paths"]["abundance_profiling"], "gene_abundance_profile_tpm.tsv"),
        # CAZy 丰度
        os.path.join(config["paths"]["cazy_annotation"], "cazy_abundance_merged.tsv"),
        # 氢酶丰度
        os.path.join(config["paths"]["hydrogenase_annotation"], "hydrogenase_abundance_with_class_names.tsv"),
        # KEGG 丰度
        os.path.join(config["paths"]["kegg_annotation"], "kegg.profile.pathway.xls"),
        os.path.join(config["paths"]["kegg_annotation"], "C.CH4.N.S/C.N.S.CH4.profile.xls"),
        os.path.join(config["paths"]["kegg_annotation"], "C.CH4.N.S/.anno.done")
# 3. 单样本处理流程 (Per-Sample Rules)
# (这些规则对每个样本独立运行，文件名含 {sample} 通配符)
# 步骤 1: fastp 质控
rule fastp:
    input:
        r1 = os.path.join(config["paths"]["raw_data"], "{sample}_R1.fq.gz"),
        r2 = os.path.join(config["paths"]["raw_data"], "{sample}_R2.fq.gz")
    output:
        r1 = temp(os.path.join(config["paths"]["fastp_out"], "{sample}.filtered_1.fastq.gz")),
        r2 = temp(os.path.join(config["paths"]["fastp_out"], "{sample}.filtered_2.fastq.gz"))
    params:
        length = config["params"]["fastp_len"]
    threads: config["threads"]["fastp"]
    log: "logs/fastp/{sample}.log"
    shell: "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} -l {params.length} -w {threads} > {log} 2>&1"
# 步骤 2: bowtie2 去宿主
rule bowtie2_remove_host:
    input:
        r1 = rules.fastp.output.r1,
        r2 = rules.fastp.output.r2
    output:
        r1 = os.path.join(config["paths"]["bowtie2_out"], "{sample}.clean.fq.1.gz"),
        r2 = os.path.join(config["paths"]["bowtie2_out"], "{sample}.clean.fq.2.gz")
    params:
        host_idx = config["db"]["host_index"],
        prefix = os.path.join(config["paths"]["bowtie2_out"], "{sample}.clean.fq")
    threads: config["threads"]["bowtie2"]
    log: "logs/bowtie2/{sample}.log"
    shell: "bowtie2 -p {threads} -x {params.host_idx} -1 {input.r1} -2 {input.r2} --un-conc-gz {params.prefix}.gz -S /dev/null > {log} 2>&1"
# 步骤 3: megahit拼接 (已修改：为 contig ID 添加样本名前缀)
rule megahit_assemble:
    input:
        r1 = rules.bowtie2_remove_host.output.r1,
        r2 = rules.bowtie2_remove_host.output.r2
    output:
        contigs = os.path.join(config["paths"]["assembly_out"], "{sample}.contigs.fa")
    params:
        min_len = config["params"]["min_contig_len"],
        out_dir = temp(os.path.join(config["paths"]["megahit_tmp"], "{sample}_megahit_out")),
        sample_name = "{sample}"
    threads: config["threads"]["megahit"]
    log: "logs/megahit/{sample}.log"
    shell:
        """
        # 1. 准备目录并运行 megahit
        rm -rf {params.out_dir}
        mkdir -p $(dirname {params.out_dir})
        megahit -1 {input.r1} -2 {input.r2} -t {threads} --min-contig-len {params.min_len} -o {params.out_dir} > {log} 2>&1
        # 2. 关键修改：重命名 FASTA header
        # 例如: '>k141_1' 变成 '>B4_1_k141_1'
        sed 's/^>/>{params.sample_name}_/' {params.out_dir}/final.contigs.fa > {output.contigs}
        """
# 步骤 4: prodigal 基因预测 和 自定义脚本过滤 (保持不变)
rule prodigal_and_filter:
    input:
        contigs = rules.megahit_assemble.output.contigs
    output:
        fna = os.path.join(config["paths"]["prodigal_filtered"], "{sample}.genes.fna"),
        faa = os.path.join(config["paths"]["prodigal_filtered"], "{sample}.genes.faa")
    params:
        raw_fna = temp(os.path.join(config["paths"]["prodigal_raw"], "{sample}.orf.fna")),
        raw_faa = temp(os.path.join(config["paths"]["prodigal_raw"], "{sample}.orf.faa")),
        raw_gff = temp(os.path.join(config["paths"]["prodigal_raw"], "{sample}.gff")),
        filter_script = os.path.join(config["paths"]["scripts"], "gene-filter.pl")
    threads: config["threads"]["prodigal"]
    log: "logs/prodigal_filter/{sample}.log"
    shell:
        """
        mkdir -p $(dirname {params.raw_fna})
        mkdir -p $(dirname {output.fna})
        prodigal -i {input.contigs} -d {params.raw_fna} -a {params.raw_faa} -o {params.raw_gff} -p meta > {log} 2>&1
        perl {params.filter_script} {params.raw_fna} {params.raw_faa} {output.fna} {output.faa} >> {log} 2>&1
        """
# 5. 聚合流程 (Aggregation Rules)
# 步骤 5: 合并所有样本的过滤后基因 (保持不变)
# 现在合并的文件中，每个基因 ID 都是全局唯一的 (例如: B4_1_k141_1_1)
rule combine_genes:
    input:
        done_files = expand(rules.prodigal_and_filter.output.fna, sample=SAMPLES)
    output:
        fna = os.path.join(config["paths"]["geneset_dir"], "combined.fna"),
        faa = os.path.join(config["paths"]["geneset_dir"], "combined.faa")
    params:
        prodigal_dir = config["paths"]["prodigal_filtered"]
    log: "logs/combine_genes.log"
    shell:
        """
        mkdir -p $(dirname {output.fna})                       
        find {params.prodigal_dir} -name "*.genes.fna" -print0 | xargs -0 cat > {output.fna}
        find {params.prodigal_dir} -name "*.genes.faa" -print0 | xargs -0 cat > {output.faa}
        """
# 步骤 6: 使用mmseqs2对蛋白质去冗余
rule mmseqs2_cluster:
    input:
        faa = rules.combine_genes.output.faa
    output:
        faa = os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.faa"),
        rep_ids = os.path.join(config["paths"]["geneset_dir"], "rep_protein_ids.txt")
    params:
        # mmseqs2的数据库和集群结果是临时的
        db_name = temp(os.path.join(config["paths"]["geneset_dir"], "mmseqs_tmp/proteinsDB")),
        cluster_name = temp(os.path.join(config["paths"]["geneset_dir"], "mmseqs_tmp/clusterRes")),
        min_id = config["params"]["mmseqs_min_id"],
        cov_mode = config["params"]["mmseqs_cov_mode"],
        c = config["params"]["mmseqs_c"]
    threads: config["threads"]["mmseqs2"]
    log: "logs/mmseqs2_cluster.log"
    shell:
        """
         rm -rf $(dirname {params.db_name})
         mkdir -p $(dirname {params.db_name})
        mmseqs createdb {input.faa} {params.db_name} > {log} 2>&1
        mmseqs cluster {params.db_name} {params.cluster_name} $(dirname {params.db_name}) --min-seq-id {params.min_id} --cov-mode {params.cov_mode} -c {params.c} -s 7 --threads {threads} >> {log} 2>&1
        mmseqs createsubdb {params.cluster_name} {params.db_name} {params.cluster_name}_rep >> {log} 2>&1
        mmseqs convert2fasta {params.cluster_name}_rep {output.faa} >> {log} 2>&1
        grep ">" {output.faa} | cut -d' ' -f1 | sed 's/>//' > {output.rep_ids}
        """
# 步骤 7: 根据去冗余后的蛋白质ID，提取对应的DNA序列
rule create_dna_catalog:
    input:
        rep_ids = rules.mmseqs2_cluster.output.rep_ids,
        combined_fna = rules.combine_genes.output.fna       
    output:
        fna = os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.fna")
    log: "logs/create_dna_catalog.log"
    shell:
        """
        samtools faidx {input.combined_fna}
        samtools faidx {input.combined_fna} -r {input.rep_ids} > {output.fna}
        rm {input.combined_fna}.fai
        """

rule bwa_index:
    input:
        fna=os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.fna")
    output:
        multiext(os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.fna"), ".amb", ".ann", ".bwt", ".pac", ".sa")
    log: "logs/bwa_index.log"
    shell: "bwa index {input.fna} > {log} 2>&1"

rule bwa_mem_sort:
    input:
        fna_idx=rules.bwa_index.output,
        r1=os.path.join(config["paths"]["bowtie2_out"], "{sample}.clean.fq.1.gz"),
        r2=os.path.join(config["paths"]["bowtie2_out"], "{sample}.clean.fq.2.gz"),
        ref=os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.fna")
    output:
        bam=temp(os.path.join(config["paths"]["abundance_profiling"], "mapping_bam_files/{sample}.bam"))
    params:
        rg_string=r"'@RG\tID:{sample}\tSM:{sample}\tPL:Illumina'"
    threads: config["threads"]["bwa_mem"]
    log: "logs/bwa_mem/{sample}.log"
    shell:
        """
        bwa mem -t {threads} -M -R {params.rg_string} {input.ref} {input.r1} {input.r2} 2> {log} | \
        samtools view -b - 2>> {log} | \
        samtools sort -@ {config[threads][samtools_sort]} -o {output.bam} - 2>> {log}
        """

rule coverm_profiling:
    input:
        bams=expand(rules.bwa_mem_sort.output.bam, sample=SAMPLES)
    output:
        profile=os.path.join(config["paths"]["abundance_profiling"], "gene_abundance_profile_tpm.tsv")
    threads: config["threads"]["coverm"]
    log: "logs/coverm.log"
    shell:
        "coverm contig --bam-files {input.bams} -m tpm -t {threads} > {output.profile} 2> {log}"
# Snakefile (替换掉整个氢酶注释模块)

# ========================================================================================
# MODULE 4: 氢酶功能注释 (DIAMOND) - 完整版
# ========================================================================================

rule hyd_diamond_initial_screen:
    input:
        faa=os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.faa")
    output:
        raw_hits=temp(os.path.join(config["paths"]["hydrogenase_annotation"], "tmp/raw_hits.m6"))
    threads: config["threads"]["diamond"]
    log: "logs/hyd_diamond_initial.log"
    shell:
        """
        mkdir -p $(dirname {output.raw_hits})
        diamond blastp -d {config[db][diamond_db_all]} -q {input.faa} \
        -e {config[params][diamond_evalue_initial]} -f 6 -o {output.raw_hits} -k 1 -p {threads} > {log} 2>&1
        """

rule hyd_filter_and_classify:
    input:
        raw_hits=rules.hyd_diamond_initial_screen.output.raw_hits,
        class_mapping=config["db"]["hyd_class_mapping"]
    output:
        nife=temp(os.path.join(config["paths"]["hydrogenase_annotation"], "tmp/NiFe.classified.tsv")),
        fefe=temp(os.path.join(config["paths"]["hydrogenase_annotation"], "tmp/FeFe.classified.tsv")),
        fe_only=temp(os.path.join(config["paths"]["hydrogenase_annotation"], "tmp/Fe_only.classified.tsv"))
    log: "logs/hyd_filter_classify.log"
    shell:
        """
        awk -F'\\t' '$3 >= {config[params][diamond_pident_filter]} && $4 >= {config[params][diamond_length_filter]}' {input.raw_hits} > {input.raw_hits}.filtered
        
        join -1 2 -2 1 -t $'\\t' <(sort -t$'\\t' -k2,2 {input.raw_hits}.filtered) <(sort -t$'\\t' -k1,1 {input.class_mapping}) | \
        awk -F'\\t' 'BEGIN{{OFS="\\t"}} {{print $2, $NF, $1, $3, $4, $11, $12}}' > {input.raw_hits}.joined
        
        grep "NiFe" {input.raw_hits}.joined > {output.nife} || touch {output.nife}
        grep "FeFe" {input.raw_hits}.joined > {output.fefe} || touch {output.fefe}
        grep -v -e "NiFe" -e "FeFe" {input.raw_hits}.joined > {output.fe_only} || touch {output.fe_only}
        """
# 确保这一行与其他的 rule 在同一层级，通常是顶格

rule hyd_validate_fefe:
    input:
        fefe_classified=rules.hyd_filter_and_classify.output.fefe,
        gene_catalog=os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.faa")
    output:
        validated_fefe=temp(os.path.join(config["paths"]["hydrogenase_annotation"], "tmp/FeFe_final.classified.tsv"))
    threads: config["threads"]["diamond"]
    log: "logs/hyd_validate_fefe.log"
    shell:
        """
        if [ -s {input.fefe_classified} ]; then
          cut -f1 {input.fefe_classified} | tr -d '\\r' | sort -u > {input.fefe_classified}.ids
            samtools faidx {input.gene_catalog}
            samtools faidx {input.gene_catalog} -r {input.fefe_classified}.ids > {input.fefe_classified}.fa
            if [ ! -s {input.fefe_classified}.fa ]; then
                echo "Warning: No sequences extracted. Creating empty output." >&2
                touch {output.validated_fefe}
                exit 0 # 正常退出

            fi
            diamond blastp -d {config[db][diamond_db_fefe]} -q {input.fefe_classified}.fa \
            -e {config[params][diamond_evalue_fefe]} -f 6 -k 1 -p {threads} > {input.fefe_classified}.secondary_hits
            if [ -s {input.fefe_classified}.secondary_hits ]; then
                cut -f1 {input.fefe_classified}.secondary_hits | sort -u > {input.fefe_classified}.validated_ids
                join -t $'\t' -1 1 -2 1 <(sort -k1,1 {input.fefe_classified}) <(sort -k1,1 {input.fefe_classified}.validated_ids) > {output.validated_fefe}
            else
                touch {output.validated_fefe}
            fi
        else
            touch {output.validated_fefe}
        fi
        """

rule hyd_combine_annotations:
    input:
        nife=rules.hyd_filter_and_classify.output.nife,
        fe_only=rules.hyd_filter_and_classify.output.fe_only,
        validated_fefe=rules.hyd_validate_fefe.output.validated_fefe
    output:
        final_annotation=os.path.join(config["paths"]["hydrogenase_annotation"], "tmp/hydrogenase_final_annotations.tsv")
    log: "logs/hyd_combine_annotations.log"
    shell:
        """
        printf "QueryID\\tHydrogenase_Class\\tSubjectID\\tPident\\tLength\\tEvalue\\tBitscore\\n" > {output.final_annotation}
        cat {input.validated_fefe} >> {output.final_annotation}
        cat {input.nife} >> {output.final_annotation}
        cat {input.fe_only} >> {output.final_annotation}
        """

rule generate_hydrogenase_abundance:
    input:
        # 正确的输入：依赖于上一步生成的最终注释文件
        final_annotation=rules.hyd_combine_annotations.output.final_annotation,
        abundance=rules.coverm_profiling.output.profile
    output:
        final_abundance=os.path.join(config["paths"]["hydrogenase_annotation"], "hydrogenase_abundance_with_class_names.tsv")
    log: "logs/generate_hyd_abundance.log"
    shell:
        """
        # 现在 {input.final_annotation} 是一个有效的输入文件了
        # 这是您脚本中最后一步的 awk 命令逻辑
        awk -F'\\t' '
            BEGIN {{ OFS = "\\t" }}
            # 构建 gene_id 到 class 的映射
            FNR == NR && NR > 1 {{ map[$1] = $2; next }}
            # 处理丰度文件
            NR != FNR {{
                if (FNR == 1) {{ $1 = "Hydrogenase_Class"; print $0; next }}
                gene_id = $1
                if (gene_id in map) {{
                    $1 = map[gene_id]
                    print $0
                }}
            }}' {input.final_annotation} {input.abundance} > {output.final_abundance} 2>{log}
        """
# Snakefile (替换掉整个 CAZy 注释模块)

# ========================================================================================
# MODULE 3: CAZy 功能注释 (run_dbcan) - 精确链式流程
# ========================================================================================

# 步骤 3a: Diamond 初步筛选
rule cazy_diamond_screen:
    input:
        faa=os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.faa")
    output:
        overview=temp(os.path.join(config["paths"]["cazy_annotation"], "diamond/overview.txt")),
        hits_faa=temp(os.path.join(config["paths"]["cazy_annotation"], "temp1.faa"))
    params:
        out_dir=os.path.join(config["paths"]["cazy_annotation"], "diamond"),
        perl_script=config["db"]["cazy_perl_script"],
        env_name=config["conda_envs"]["dbcan"]
    threads: config["threads"]["dbcan"]
    log: "logs/cazy_diamond.log"
    shell:
        """
        conda run -n {params.env_name} --no-capture-output bash -c '
            run_dbcan {input.faa} protein --out_dir {params.out_dir} \
            --db_dir {config[db][dbcan_db_dir]} --tools diamond --dia_cpu {threads} \
            --dia_eval {config[params][dbcan_dia_eval]} > {log} 2>&1
            
            perl {params.perl_script} {input.faa} {output.overview} -format 2 > {output.hits_faa} 2>> {log}
        '
        """

# 步骤 3b: HMMER 精确比对
rule cazy_hmmer_scan:
    input:
        # 输入是上一步筛选出的序列
        hits_faa=rules.cazy_diamond_screen.output.hits_faa
    output:
        overview=temp(os.path.join(config["paths"]["cazy_annotation"], "hmmer/overview.txt")),
        hits_faa=temp(os.path.join(config["paths"]["cazy_annotation"], "temp2.faa"))
    params:
        out_dir=os.path.join(config["paths"]["cazy_annotation"], "hmmer"),
        perl_script=config["db"]["cazy_perl_script"],
        env_name=config["conda_envs"]["dbcan"]
    threads: config["threads"]["dbcan"]
    log: "logs/cazy_hmmer.log"
    shell:
        """
        conda run -n {params.env_name} --no-capture-output bash -c '
            run_dbcan {input.hits_faa} protein --out_dir {params.out_dir} \
            --db_dir {config[db][dbcan_db_dir]} --tools hmmer --hmm_cpu {threads} \
            --hmm_eval {config[params][dbcan_hmm_eval]} --hmm_cov {config[params][dbcan_hmm_cov]} > {log} 2>&1

            perl {params.perl_script} {input.hits_faa} {output.overview} -format 2 > {output.hits_faa} 2>> {log}
        '
        """

# 步骤 3c: dbcan-sub 注释
rule cazy_dbcansub:
    input:
        # 输入是上一步hmmer筛选出的序列
        hits_faa=rules.cazy_hmmer_scan.output.hits_faa
    output:
        overview=temp(os.path.join(config["paths"]["cazy_annotation"], "sub/overview.txt"))
    params:
        out_dir=os.path.join(config["paths"]["cazy_annotation"], "sub"),
        env_name=config["conda_envs"]["dbcan"]
    threads: config["threads"]["dbcan"]
    log: "logs/cazy_dbcansub.log"
    shell:
        """
        conda run -n {params.env_name} --no-capture-output \
        run_dbcan {input.hits_faa} protein --out_dir {params.out_dir} \
        --db_dir {config[db][dbcan_db_dir]} --tools dbcansub --dbcan_thread {threads} > {log} 2>&1
        """

# 步骤 3d: 解析并合并所有证据
rule cazy_parse_and_combine:
    input:
        dia_overview=rules.cazy_diamond_screen.output.overview,
        hmm_overview=rules.cazy_hmmer_scan.output.overview,
        sub_overview=rules.cazy_dbcansub.output.overview,
    output:
        final_report=os.path.join(config["paths"]["cazy_annotation"], "combine.txt")
    params:
        dia_parsed=temp(os.path.join(config["paths"]["cazy_annotation"], "dia_tmp.txt")),
        hmm_parsed=temp(os.path.join(config["paths"]["cazy_annotation"], "hmm_tmp.txt")),
        sub_parsed=temp(os.path.join(config["paths"]["cazy_annotation"], "sub_tmp.txt")),
        out_dir=config["paths"]["cazy_annotation"],
        r_script=config["db"]["cazy_r_script"],
        env_name=config["conda_envs"]["dbcan"]
    log: "logs/cazy_combine.log"
    shell:
        """
        # Step 1: Parse individual overview files
        awk -F'\\t' 'NR>1 {{ if ($5 ~ /\\+/) {{ split($5, arr, "+"); for (i in arr) {{ print $1 "\\t" arr[i]; }} }} else {{ print $1 "\\t" $5; }} }}' {input.dia_overview} > {params.dia_parsed}
        awk -F'\\t' 'NR>1 {{ if ($3 ~ /\\+/) {{ split($3, arr, "+"); for (i in arr) {{ print $1 "\\t" arr[i]; }} }} else {{ print $1 "\\t" $3; }} }}' {input.hmm_overview} > {params.hmm_parsed}
        awk -F'\\t' 'NR>1 {{ if ($4 ~ /\\+/) {{ split($4, arr, "+"); for (i in arr) {{ print $1 "\\t" arr[i]; }} }} else {{ print $1 "\\t" $4; }} }}' {input.sub_overview} > {params.sub_parsed}

        # Step 2: Combine with R script
        conda run -n {params.env_name} --no-capture-output bash -c '
            cp {params.r_script} {params.out_dir}/
            cd {params.out_dir} && \
            Rscript combine.r -m hmm_tmp.txt -d dia_tmp.txt -s sub_tmp.txt -o combine.txt
        ' > {log} 2>&1
        """

# 步骤 3e: 生成最终的CAZy丰度表 (之前 process_cazy_results 的后半部分)
rule generate_cazy_abundance:
    input:
        # 输入依赖于上一步生成的合并报告
        annotation_file=rules.cazy_parse_and_combine.output.final_report,
        abundance=rules.coverm_profiling.output.profile
    output:
        final_abundance=os.path.join(config["paths"]["cazy_annotation"], "cazy_abundance_merged.tsv")
    log: "logs/generate_cazy_abundance.log"
    shell:
        """
        # This is the final awk command to expand multi-family annotations
        awk -F'\\t' '
    BEGIN {{ OFS = "\\t" }}
    FNR == NR && NR > 1 {{
        gene = $1; family = $2;
        genes[gene][length(genes[gene])+1] = family;
    }}
    NR != FNR {{
        if (FNR == 1) {{
            $1 = "CAZy_Family";
            print $0;
            ncol = NF;
            next
        }}
        gene_id = $1
        if (gene_id in genes) {{
            for (i in genes[gene_id]) {{
                fam = genes[gene_id][i]
                if (!(fam in fam_seen)) {{
                    fam_seen[fam] = 1
                    fam_order[++fam_n] = fam
                }}
                for (c = 2; c <= ncol; c++) {{
                    fam_sum[fam][c] += $c
                }}
            }}
        }}
    }}
    END {{
        for (i = 1; i <= fam_n; i++) {{
            fam = fam_order[i]
            line = fam
            for (c = 2; c <= ncol; c++) {{
                line = line OFS fam_sum[fam][c]
            }}
            print line
        }}
    }}' {input.annotation_file} {input.abundance} > {output.final_abundance} 2>{log}
        """
#KEGGzhushi
# ========================================================================================
rule kofamscan:
    input:
        faa=os.path.join(config["paths"]["geneset_dir"], "non_redundant_geneset.faa")
    output:
        kegg_raw=os.path.join(config["paths"]["kegg_annotation"], "kegg.txt")
    params:
        env_name=config["conda_envs"]["kofamscan"] # 从config读取环境名
    threads: config["threads"]["kofamscan"]
    # 移除 conda: "envs/kofamscan.yaml"
    log: "logs/kofamscan.log"
    shell:
        """
        conda run -n {params.env_name} --no-capture-output \
        exec_annotation {input.faa} -o {output.kegg_raw} \
        -p {config[db][kofamscan_db_dir]}/profiles/ -k {config[db][kofamscan_db_dir]}/ko_list \
        --cpu {threads} > {log} 2>&1
        """


# Snakefile (修正后的 process_kegg_results 规则)

rule process_kegg_results:
    input:
        kegg_raw=rules.kofamscan.output.kegg_raw,
        abundance=rules.coverm_profiling.output.profile
    output:
        entry_profile=os.path.join(config["paths"]["kegg_annotation"], "kegg.profile.entry.xls"),
        pathway_profile=os.path.join(config["paths"]["kegg_annotation"], "kegg.profile.pathway.xls"),
        # 这个文件是由 'kegg.func.metabolism.pl' 生成的，是下一个规则的输入
        pathway_txt=os.path.join(config["paths"]["kegg_annotation"], "pathway.txt")
    # ========================================================= #
    # ===========  params 块现在回到了正确的位置 ============ #
    # ========================================================= #
    params:
        kegg_scripts=config["db"]["kegg_scripts_dir"],
        kegg_dir=config["paths"]["kegg_annotation"],
        env_name=config["conda_envs"]["kofamscan"] # 从config读取环境名
    log: "logs/process_kegg.log"
    shell:
        """
        # 使用 conda run 来执行后续的 perl 脚本
        conda run -n {params.env_name} --no-capture-output bash -c '
            cd {params.kegg_dir} && \
            # Step 2: Filter results
            perl {params.kegg_scripts}/filter_kofam.pl kegg.txt \
            {params.kegg_scripts}/K.descript.txt {params.kegg_scripts}/K.ko.map.txt {params.kegg_scripts}/ko.layer.txt && \
            # Step 4: Generate KO abundance profile
            perl {params.kegg_scripts}/4-10.ko_profile.pl kegg.category.xls {input.abundance} kegg.profile && \
            # Step 5: Metabolic pathway analysis
            perl {params.kegg_scripts}/kegg.func.metabolism.pl {params.kegg_scripts}/K.ko.map.txt kegg.profile.entry.xls
        ' > {log} 2>&1
        """
# Snakefile (替换为这个最终版本的规则)

# ========================================================================================
# 最终且完整的 KEGG 特定通路分析规则 (C/N/S/CH4)
rule kegg_cns_pathway_analysis:
    input:
        profile=rules.process_kegg_results.output.pathway_profile,
        pathway_txt=rules.process_kegg_results.output.pathway_txt
    output:
        profile_out=os.path.join(config["paths"]["kegg_annotation"], "C.CH4.N.S", "C.N.S.CH4.profile.xls"),
        done=os.path.join(config["paths"]["kegg_annotation"], "C.CH4.N.S", ".anno.done")
    params:
        cns_dir=os.path.join(config["paths"]["kegg_annotation"], "C.CH4.N.S"),
        kegg_scripts=config["db"]["kegg_scripts_dir"]
    log:
        "logs/kegg_cns_analysis.log"
    shell:
        """

        # --- 步骤 6 & 7: 准备并运行 C/N/S/CH4 注释脚本 ---

        mkdir -p {params.cns_dir}

        cp {input.pathway_txt} {params.cns_dir}/pathway.txt && \
        (cd {params.cns_dir} && perl {params.kegg_scripts}/C.N.S.CH4.anno.pl pathway.txt) > {log} 2>&1

        cat "{input.profile}" | perl -e '$h=<>; print "$h"; while(<>){{chomp;my @f=split /\\t/;if($f[0] eq "ko01200" || $f[0] eq "ko00680" || $f[0] eq "ko00910" || $f[0] eq "ko00920"){{ print "$_\\n"; }}}}' > "{output.profile_out}"

        touch {output.done}
        """
