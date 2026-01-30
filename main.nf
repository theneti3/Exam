params.accession = "M21012"
params.in = null // def. in for input files
params.out ="results" // default output folder



workflow{

 if (params.in == null) {
        println ("Missing --in -> Please provide name of Subdirectory with input fasta")
        exit 1
    }    

def ch_reference = fetch_reference(params.accession)

def ch_input_files = channel.fromPath("${params.in}/*fasta").collect()

ch_to_merge = ch_reference.mix(ch_input_files).collect()

ch_merged = merge_fasta(ch_to_merge)

ch_alignment = run_mafft(ch_merged)

run_trimal(ch_alignment)

}

process fetch_reference {
    conda "bioconda::entrez-direct=24.0"

    input:
      val accession

    output:
      path "${accession}.fasta"

    script:
    """
    esearch -db nucleotide -query "$accession" | efetch -format fasta > "${accession}.fasta"
    """
}

process merge_fasta {

    input:
        path all_fasta

    output:
        path "merged.fasta"
    script:
    """
    cat ${all_fasta}> merged.fasta
    """
}

process run_mafft {
    conda "bioconda::mafft=7.525"

    input:
        path merged_file

    output:
        path  "alignment.fasta"

    script:
    """
    mafft --auto "${merged_file}" > alignment.fasta
    """
}

process run_trimal {
    conda "bioconda::trimal=1.5.0"
    publishDir "${params.out}", mode: 'copy'

    input:
        path align_file

    output:
        path "trimmed_alignment.fasta", emit: fasta
        path "report.html", emit: report

    script:
    """
    trimal -in ${align_file} -out trimmed_alignment.fasta -htmlout report.html -automated1
    """
}