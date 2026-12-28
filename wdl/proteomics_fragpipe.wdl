version 1.0

# Label-free (DDA) proteomics with FragPipe: MSFragger search, Percolator/Philosopher FDR control and IonQuant
# quantification with match-between-runs (task fragpipe), then MoTrPAC protein and peptide tables, a run
# manifest and a report (task lfquant).
#
# FragPipe is not in the pipeline images: each user gives their own licensed FragPipe zip (see the README).

workflow proteomics_fragpipe {
    meta {
        author: "David Jimenez-Morales"
        version: "v0.1.0"

        task_labels: {
            fragpipe: {
                task_name: "FragPipe",
                description: "Peptide identification (MSFragger), FDR control (Percolator, Philosopher) and label-free quantification with match-between-runs (IonQuant)"
            },
            lfquant: {
                task_name: "LFQuant",
                description: "MoTrPAC protein and peptide tables, run manifest and pipeline report from the FragPipe results"
            }
        }
    }

    input {
        # Raw files to process and the batch's sample sheet (the site's MoTrPAC metadata_sample.txt)
        Array[File] raw_file
        File metadata_sample

        # Protein database: FASTA (targets and contaminants, no decoys) and its MoTrPAC database bundle
        File fasta_sequence_db
        File db_bundle_manifest
        File db_bundle_table

        # FragPipe: the user's licensed zip (25.0 or later) and the settings that replace those of its LFQ-MBR workflow
        File fragpipe_package
        File fragpipe_workflow_overrides

        String results_prefix

        # Docker and resources
        String fragpipe_docker
        Int fragpipe_ncpu
        Int fragpipe_ramGB
        Int fragpipe_disk
        String lfquant_docker
        Int lfquant_ncpu = 4
        Int lfquant_ramGB = 16
        Int lfquant_disk = 50
        Int num_preemptible_attempts = 0
    }

    call fragpipe {
        input:
            raw_file = raw_file,
            metadata_sample = metadata_sample,
            fasta_sequence_db = fasta_sequence_db,
            fragpipe_package = fragpipe_package,
            workflow_overrides = fragpipe_workflow_overrides,
            docker = fragpipe_docker,
            ncpu = fragpipe_ncpu,
            ramGB = fragpipe_ramGB,
            disk = fragpipe_disk,
            preemptible = num_preemptible_attempts
    }

    call lfquant {
        input:
            combined_protein = fragpipe.combined_protein,
            combined_peptide = fragpipe.combined_peptide,
            experiments = fragpipe.experiments,
            metadata_sample = metadata_sample,
            fasta_sequence_db = fasta_sequence_db,
            db_bundle_manifest = db_bundle_manifest,
            db_bundle_table = db_bundle_table,
            fragpipe_workflow = fragpipe.workflow_used,
            fragpipe_log = fragpipe.fragpipe_log,
            results_prefix = results_prefix,
            docker = lfquant_docker,
            ncpu = lfquant_ncpu,
            ramGB = lfquant_ramGB,
            disk = lfquant_disk,
            preemptible = num_preemptible_attempts
    }

    output {
        File fragpipe_output_tar = fragpipe.fragpipe_output_tar
        File results_protein_intensity = lfquant.results_protein_intensity
        File results_protein_maxlfq = lfquant.results_protein_maxlfq
        File results_peptide_intensity = lfquant.results_peptide_intensity
        File results_samples = lfquant.results_samples
        File run_manifest = lfquant.run_manifest
        File pipeline_report = lfquant.pipeline_report
    }
}

task fragpipe {
    input {
        Array[File] raw_file
        File metadata_sample
        File fasta_sequence_db
        File fragpipe_package
        File workflow_overrides
        String docker
        Int ncpu
        Int ramGB
        Int disk
        Int preemptible
    }

    # FragPipe gets the machine's memory minus 4 GB for the operating system and native tools
    Int fragpipe_ram = if ramGB > 8 then ramGB - 4 else ramGB

    command <<<
        set -euo pipefail
        bash /app/run_fragpipe.sh \
            --package "~{fragpipe_package}" \
            --overrides "~{workflow_overrides}" \
            --fasta "~{fasta_sequence_db}" \
            --metadata "~{metadata_sample}" \
            --raw-list "~{write_lines(raw_file)}" \
            --threads ~{ncpu} \
            --ram ~{fragpipe_ram} \
            --out fragpipe_output

        # Keep FragPipe's results, per-sample tables, logs, settings and summary report; leave out the large
        # search work files (pepXML, Percolator input, interact pep.xml, MSBooster predictions)
        tar -czf fragpipe_output.tar.gz \
            --exclude='*.pepXML' --exclude='*.pin' --exclude='*.pep.xml' --exclude='fragpipe_output/MSBooster' \
            fragpipe_output
        cp fragpipe_output/log_*.txt fragpipe_log.txt
    >>>

    output {
        File combined_protein = "fragpipe_output/combined_protein.tsv"
        File combined_peptide = "fragpipe_output/combined_peptide.tsv"
        File experiments = "fragpipe_output/experiments.tsv"
        File workflow_used = "fragpipe_output/fragpipe.workflow"
        File fragpipe_log = "fragpipe_log.txt"
        File fragpipe_output_tar = "fragpipe_output.tar.gz"
    }

    runtime {
        docker: docker
        cpu: ncpu
        memory: "~{ramGB} GB"
        disks: "local-disk ~{disk} SSD"
        preemptible: preemptible
    }

    parameter_meta {
        raw_file: {
            label: "Thermo .raw files"
        }
        metadata_sample: {
            type: "parameter",
            label: "MoTrPAC metadata_sample.txt"
        }
        fasta_sequence_db: {
            type: "sequence_db"
        }
        fragpipe_package: {
            type: "parameter",
            label: "Licensed FragPipe Linux zip (25.0 or later)"
        }
        workflow_overrides: {
            type: "parameter",
            label: "FragPipe workflow overrides (key=value)"
        }
    }
}

task lfquant {
    input {
        File combined_protein
        File combined_peptide
        File experiments
        File metadata_sample
        File fasta_sequence_db
        File db_bundle_manifest
        File db_bundle_table
        File fragpipe_workflow
        File fragpipe_log
        String results_prefix
        String docker
        Int ncpu
        Int ramGB
        Int disk
        Int preemptible
    }

    command <<<
        set -euo pipefail
        python -m lfquant \
            --protein "~{combined_protein}" \
            --peptide "~{combined_peptide}" \
            --experiments "~{experiments}" \
            --metadata "~{metadata_sample}" \
            --fasta "~{fasta_sequence_db}" \
            --bundle-manifest "~{db_bundle_manifest}" \
            --bundle-table "~{db_bundle_table}" \
            --fragpipe-workflow "~{fragpipe_workflow}" \
            --fragpipe-log "~{fragpipe_log}" \
            --prefix "~{results_prefix}" \
            --out lfquant_output
    >>>

    output {
        File results_protein_intensity = glob("lfquant_output/*-protein-intensity.txt")[0]
        File results_protein_maxlfq = glob("lfquant_output/*-protein-maxlfq.txt")[0]
        File results_peptide_intensity = glob("lfquant_output/*-peptide-intensity.txt")[0]
        File results_samples = glob("lfquant_output/*-samples.txt")[0]
        File run_manifest = glob("lfquant_output/*run_manifest.json")[0]
        File pipeline_report = glob("lfquant_output/PIPELINE-REPORT-*.md")[0]
    }

    runtime {
        docker: docker
        cpu: ncpu
        memory: "~{ramGB} GB"
        disks: "local-disk ~{disk} HDD"
        preemptible: preemptible
    }

    parameter_meta {
        fasta_sequence_db: {
            type: "sequence_db"
        }
        db_bundle_manifest: {
            type: "parameter",
            label: "Database bundle manifest"
        }
        db_bundle_table: {
            type: "parameter",
            label: "Database bundle annotation table"
        }
    }
}
