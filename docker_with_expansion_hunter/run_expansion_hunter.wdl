version 1.0

# Runs ExpansionHunter (bw2 fork, optimized-streaming mode) on a full CRAM, which the task copies to the VM's disk. See
# run_expansion_hunter_using_make_minicram.wdl for a version that only reads the parts of the CRAM that ExpansionHunter
# needs for the given TR catalog.
#
# The task prints lines that start with COST_LOG to its stdout, with what's needed to estimate its cost afterwards: the
# VM's machine type and provisioning model (spot or standard), its CPUs and memory, the disk size, the number of CRAM
# bytes read from storage (what Nearline retrieval is charged on) and how long each step took. Each attempt of a
# preempted task prints its own, since each one copies the CRAM again. List them with:
#   gsutil cat <task call folder>/stdout | grep ^COST_LOG
#
# While ExpansionHunter runs, a background helper process copies its incomplete output files to
# <output_bucket>/checkpoints/<cram name without .cram>.<hash of the inputs>/ every checkpoint_interval_seconds, so
# that, if the VM is preempted, the subsequent rerun resumes from the last checkpoint instead of starting over. The
# checkpoint folder is deleted once the json.gz is in output_bucket.
#
# The following output file is written to the output_bucket:
#   <output_bucket>/<cram name without .cram>.json.gz


workflow RunExpansionHunter {
    input {
        File cram
        File crai
        File reference_fasta
        File reference_fasta_fai
        File tandem_repeat_catalog
        String sex
        String output_bucket
        String? sample_id
        String? requester_pays_project

        # The latest image built from docker_with_expansion_hunter/ (see sha256_dockerhub.txt)
        String docker = "weisburd/str-analysis-with-expansion-hunter@sha256:6784692e1189bd1c31812ebd482a6e3f36ade3791ab4bb10797ee9ba35c1b96b"
        Int checkpoint_interval_seconds = 600
        Int? expansion_hunter_disk_size_gb
        String expansion_hunter_disk_type = "HDD"
        Int expansion_hunter_cpus = 2
        Int expansion_hunter_memory_gb = 13
        Int expansion_hunter_threads = 4
        Int preemptible_tries = 3
    }

    parameter_meta {
        cram: "Input CRAM. The task copies it to the VM itself rather than through Cromwell, so that it can log the copy's duration and size"
        crai: "Index of the input CRAM"
        requester_pays_project: "Google Cloud project to bill when copying the CRAM and its index from a requester-pays bucket. Defaults to the project that the VM runs in"
        reference_fasta: "Reference genome FASTA that the CRAM was aligned to"
        reference_fasta_fai: "Index of reference_fasta. It must be in the same bucket folder as reference_fasta"
        tandem_repeat_catalog: "ExpansionHunter variant catalog (.json or .json.gz)"
        sex: "'male' or 'female' (in any capitalization), passed to ExpansionHunter --sex"
        output_bucket: "gs:// folder where the ExpansionHunter json.gz and the checkpoints are written"
        sample_id: "SampleId written to the ExpansionHunter output. Defaults to the CRAM file name without .cram"
        expansion_hunter_disk_size_gb: "Overrides the ExpansionHunter step's disk size, which defaults to the size of the inputs plus 10 GB. That's enough for catalogs of up to ~1M loci. The whole 5.6M-locus TRExplorer catalog needs ~25 GB more than the inputs"
        expansion_hunter_disk_type: "'HDD' or 'SSD'. With HDD, reading the CRAM may be limited by the disk's throughput, which grows with its size, while SSD has a high minimum throughput at any size, for a few cents more per run"
        expansion_hunter_cpus: "Number of CPUs of the ExpansionHunter VM"
        expansion_hunter_memory_gb: "Memory of the ExpansionHunter VM, in GB. Google Batch picks the cheapest machine type with at least this much"
        expansion_hunter_threads: "ExpansionHunter --threads. Can be more than expansion_hunter_cpus, so that threads waiting on reads don't leave CPUs idle"
    }

    String output_dir = sub(output_bucket, "/+$", "")
    String output_prefix = basename(cram, ".cram")

    call ExpansionHunter {
        input:
            cram = cram,
            crai = crai,
            reference_fasta = reference_fasta,
            reference_fasta_fai = reference_fasta_fai,
            tandem_repeat_catalog = tandem_repeat_catalog,
            sex = sex,
            sample_id = select_first([sample_id, output_prefix]),
            output_dir = output_dir,
            output_prefix = output_prefix,
            requester_pays_project = requester_pays_project,
            docker = docker,
            checkpoint_interval_seconds = checkpoint_interval_seconds,
            disk_size_gb_override = expansion_hunter_disk_size_gb,
            disk_type = expansion_hunter_disk_type,
            cpus = expansion_hunter_cpus,
            memory_gb = expansion_hunter_memory_gb,
            threads = expansion_hunter_threads,
            preemptible_tries = preemptible_tries,
    }

    output {
        String expansion_hunter_json_path = ExpansionHunter.json_path
    }
}

task ExpansionHunter {
    input {
        File cram
        File crai
        File reference_fasta
        File reference_fasta_fai
        File tandem_repeat_catalog
        String sex
        String sample_id
        String output_dir
        String output_prefix
        String? requester_pays_project
        String docker
        Int checkpoint_interval_seconds
        Int? disk_size_gb_override
        String disk_type
        Int cpus
        Int memory_gb
        Int threads
        Int preemptible_tries
        # false lets the task succeed even if its command fails (e.g. ExpansionHunter running out of memory), so that a
        # benchmark of many settings still produces its cost table. The exit code is logged as COST_LOG task_exit_code.
        Boolean fail_task_if_command_fails = true
    }

    parameter_meta {
        # Cromwell passes the gs:// paths, and the command copies the files, so the copy can be timed and logged
        cram: {
            localization_optional: true
        }
        crai: {
            localization_optional: true
        }
    }

    # In addition to the CRAM, reference and catalog, the disk must store ExpansionHunter's per-contig temp output files,
    # the snapshot of them that the checkpoint uploader copies to the output bucket to enable --resume, and the
    # final output files. In previous tests, these took at most 5.4GB with a ~225k-locus catalog. They grow with the
    # number of loci, so much larger catalogs need disk_size_gb_override.
    Int disk_size_gb = select_first([disk_size_gb_override,
        ceil(size(cram, "GB") + size(crai, "GB") + size(reference_fasta, "GB") + size(reference_fasta_fai, "GB") + size(tandem_repeat_catalog, "GB")) + 10])

    String cram_filename = "~{output_prefix}.cram"
    String processed_loci_filename = "~{output_prefix}.processed_loci.txt"

    command <<<
        set -euxo pipefail

        # COST_LOG lines (see the comment at the top of this file). The VM details come from the Compute Engine metadata
        # server, which is reachable from the VM even when it has no internet access.
        log_cost() {
            echo "COST_LOG $1 $2"
        }
        get_vm_metadata() {
            curl -sf -H "Metadata-Flavor: Google" "http://metadata.google.internal/computeMetadata/v1/instance/$1" || echo unknown
        }
        # However the command ends, log its exit code, the end time and how long the VM has been running (the seconds
        # since it booted, i.e. how long it has been billed so far, including VM startup, the image pull and Cromwell's
        # copying of the reference and catalog, which all happen before this command starts), so that a failed
        # attempt's cost can still be computed
        log_task_end() {
            local exit_code=$?
            log_cost task_exit_code "$exit_code"
            log_cost task_end_time "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
            log_cost vm_uptime_seconds_at_task_end "$(awk '{print $1}' /proc/uptime)"
        }
        trap log_task_end EXIT
        log_cost task_start_time "$(date -u +%Y-%m-%dT%H:%M:%SZ)"

        # Check that this task can write a file to the output bucket and delete it, so that a missing permission fails
        # the task now rather than after ExpansionHunter has run for hours. Deleting is needed to update the
        # checkpoint files, to delete them at the end, and to replace a json.gz left there by an earlier run.
        OUTPUT_BUCKET_TEST_FILENAME=~{output_prefix}.test_of_output_bucket_write_and_delete_permissions.txt
        echo "test" > "$OUTPUT_BUCKET_TEST_FILENAME"
        if ! gcloud storage cp "$OUTPUT_BUCKET_TEST_FILENAME" ~{output_dir}/ \
                || ! gcloud storage rm "~{output_dir}/$OUTPUT_BUCKET_TEST_FILENAME"; then
            echo "ERROR: could not write a test file to ~{output_dir}/ and then delete it. The account this task runs as needs a role on the bucket that allows both, such as Storage Object User." >&2
            exit 1
        fi
        rm "$OUTPUT_BUCKET_TEST_FILENAME"

        log_cost vm_machine_type "$(get_vm_metadata machine-type | sed 's|.*/||')"
        log_cost vm_zone "$(get_vm_metadata zone | sed 's|.*/||')"
        log_cost vm_preemptible "$(get_vm_metadata scheduling/preemptible)"
        log_cost vm_provisioning_model "$(get_vm_metadata scheduling/provisioning-model)"
        log_cost vm_cpus "$(nproc)"
        log_cost vm_memory_kb "$(awk '/MemTotal/ {print $2}' /proc/meminfo)"
        log_cost cpus_requested ~{cpus}
        log_cost memory_gb_requested ~{memory_gb}
        log_cost expansion_hunter_threads ~{threads}
        log_cost disk_size_gb_requested ~{disk_size_gb}
        log_cost disk_type_requested ~{disk_type}
        log_cost catalog_path ~{tandem_repeat_catalog}
        # The loci are counted without loading the catalog into memory, since the whole 5.6M-locus TRExplorer catalog
        # doesn't fit in 13 GB once parsed. Every locus has one "LocusId" key, and splitting the text at each { puts at
        # most one locus on a line, even if the catalog is written as a single line. gzip -cdf also reads a catalog
        # that isn't gzipped.
        log_cost catalog_loci "$(gzip -cdf ~{tandem_repeat_catalog} | tr '{' '\n' | grep -c '"LocusId"')"
        log_cost disk_size_bytes_mounted "$(df -B1 --output=size . | tail -1 | tr -d ' ')"

        # Copy the CRAM and its index to fixed names in the working directory, where ExpansionHunter looks for
        # <reads>.crai. Every byte copied counts toward Nearline retrieval charges, and a preempted attempt copies the
        # whole CRAM again.
        #
        # A requester-pays bucket needs a Google Cloud project to bill. That's requester_pays_project when it's set.
        # Otherwise, the copy is first tried without a project, and if it fails because the bucket is requester-pays,
        # it's repeated with the project that this VM runs in, which is the project Cromwell bills when it copies
        # input files itself. The VM's project isn't passed to every copy because Cloud Storage would then bill it for
        # buckets that aren't requester-pays too.
        REQUESTER_PAYS_PROJECT="~{requester_pays_project}"
        copy_from_bucket_to_vm() {
            if [ -n "$REQUESTER_PAYS_PROJECT" ]; then
                gcloud storage cp --billing-project="$REQUESTER_PAYS_PROJECT" "$1" "$2"
            elif ! gcloud storage cp "$1" "$2" 2> gcloud_storage_cp_stderr.txt; then
                cat gcloud_storage_cp_stderr.txt >&2
                grep -qi "requester pays" gcloud_storage_cp_stderr.txt || return 1
                local vm_project
                vm_project=$(curl -sf -H "Metadata-Flavor: Google" http://metadata.google.internal/computeMetadata/v1/project/project-id)
                echo "$1 is in a requester-pays bucket and requester_pays_project isn't set, billing the VM's project: $vm_project"
                gcloud storage cp --billing-project="$vm_project" "$1" "$2"
            fi
        }
        CRAM_DOWNLOAD_START_SECONDS=$(date +%s.%N)
        copy_from_bucket_to_vm "~{cram}" ~{cram_filename}
        copy_from_bucket_to_vm "~{crai}" ~{cram_filename}.crai
        log_cost cram_and_crai_download_seconds \
            "$(awk -v start="$CRAM_DOWNLOAD_START_SECONDS" -v end="$(date +%s.%N)" 'BEGIN { printf "%.1f", end - start }')"
        log_cost cram_bytes_downloaded "$(stat -c %s ~{cram_filename})"
        log_cost crai_bytes_downloaded "$(stat -c %s ~{cram_filename}.crai)"

        # - --max-depth 150 is ExpansionHunter's default. It's set explicitly because builds of the fork from before
        #   2026-10-20 raised the default to 500 whenever --output-motif-composition was on, so a run that overrides
        #   the docker input with an older image still uses 150.
        # - --sex is lower-cased because ExpansionHunter accepts only 'male' or 'female', while sample tables often have
        #   'Male' or 'Female'.
        # - The consensus sequence of each allele is written by default (see Haplotypes in ExpansionHunter's
        #   docs/05_OutputJsonFiles.md), so there's no --disable-consensus-sequences. The motif counts and longest pure
        #   segments from --output-motif-composition all-loci are written for every locus that has a single repeat with
        #   a motif of at least 2bp and at most a third of the read length.
        EXPANSION_HUNTER_ARGS=(
            --analysis-mode optimized-streaming
            --sample-id ~{sample_id}
            --sex "$(echo '~{sex}' | tr '[:upper:]' '[:lower:]')"
            --output-motif-composition all-loci
            --max-depth 150
            --compress-output-files
        )

        # ExpansionHunter resumes from a checkpoint only if its run signature (reads, reference,
        # catalog path and size, sex and genotyping options) matches that of the previous run. Naming the checkpoint
        # folder after a hash of these inputs ensures that this condition is met. The CRAM's gs:// path is in the
        # hash so that two CRAMs with the same file name in different bucket folders don't share a checkpoint.
        CHECKPOINT_KEY=$(printf '%s\n' "~{docker}" "~{cram}" "~{reference_fasta}" "~{tandem_repeat_catalog}" \
            "$(md5sum < ~{tandem_repeat_catalog})" "${EXPANSION_HUNTER_ARGS[*]}" | sha256sum | cut -c 1-12)
        CHECKPOINT_URL="~{output_dir}/checkpoints/~{output_prefix}.${CHECKPOINT_KEY}/"

        # Check whether an earlier attempt left a checkpoint, distinguishing "none exists" from "error while checking"
        CHECKPOINT_LS=""
        CHECKPOINT_FOUND=""
        CHECKPOINT_WAIT=10
        for try in 1 2 3 4 5; do
            if CHECKPOINT_LS=$(gcloud storage ls "${CHECKPOINT_URL}~{processed_loci_filename}" 2>&1); then
                CHECKPOINT_FOUND=yes
                break
            fi
            case "$CHECKPOINT_LS" in
                *"matched no objects"*)
                    CHECKPOINT_FOUND=no
                    break ;;
            esac
            echo "Could not check for a checkpoint (try $try of 5): $CHECKPOINT_LS"
            if [ "$try" -lt 5 ]; then
                sleep $CHECKPOINT_WAIT
                CHECKPOINT_WAIT=$(( CHECKPOINT_WAIT * 2 ))
            fi
        done
        log_cost resumed_from_checkpoint "$CHECKPOINT_FOUND"
        if [ "$CHECKPOINT_FOUND" = "yes" ]; then
            echo "Found a checkpoint from an earlier attempt, resuming: $CHECKPOINT_URL"
            gcloud storage cp "${CHECKPOINT_URL}*" .
        elif [ "$CHECKPOINT_FOUND" = "no" ]; then
            echo "No checkpoint for this sample, ExpansionHunter will genotype the whole catalog"
        else
            echo "Gave up checking whether a checkpoint exists: $CHECKPOINT_LS"
            echo "Failing this attempt rather than starting over, which would overwrite it"
            exit 1
        fi

        # Keep copying ExpansionHunter's unfinished output to the checkpoint folder while it runs. Each round first copies
        # the processed-loci list into a local snapshot folder and then the per-contig temp files. cp -pu re-copies only the
        # files that changed since the last round, and keeps their modification times, so gcloud storage rsync skips
        # the contigs that are already finished. A round whose copies fail (e.g. ExpansionHunter deleting its temp
        # files at the end) uploads nothing.
        #
        # The upload keeps the same order: the temp files first, and the list only once all of them have uploaded, so
        # that the list in the bucket only ever describes bytes that every temp file in the bucket holds.
        #
        # The loop sleeps in 1-second steps so that it notices the stop file written once ExpansionHunter finishes
        # right away, while letting an upload that's already under way finish before the checkpoint folder is deleted.
        mkdir -p checkpoint_snapshot/contig_files
        (
            set +ex
            while true; do
                for second in $(seq ~{checkpoint_interval_seconds}); do
                    [ -e stop_checkpoint_uploader ] && exit 0
                    sleep 1
                done
                if [ -s ~{processed_loci_filename} ] \
                        && cp -p ~{processed_loci_filename} checkpoint_snapshot/ \
                        && cp -pu ~{output_prefix}.contig*.json ~{output_prefix}.contig*.vcf checkpoint_snapshot/contig_files/; then
                    gcloud storage rsync checkpoint_snapshot/contig_files "$CHECKPOINT_URL" \
                        && gcloud storage cp checkpoint_snapshot/~{processed_loci_filename} "${CHECKPOINT_URL}~{processed_loci_filename}" \
                        || echo "Checkpoint upload failed, will try again next round"
                fi
                echo "Checkpoint round disk usage: $(df -h . | tail -1)"
            done
        ) &
        CHECKPOINT_UPLOADER_PID=$!
        echo "Checkpoint uploader running as $CHECKPOINT_UPLOADER_PID, every ~{checkpoint_interval_seconds}s, to $CHECKPOINT_URL"

        # --resume is passed whether or not a checkpoint was restored: with nothing to resume from, ExpansionHunter
        # starts from the beginning and keeps its --resume files up to date as it goes. /usr/bin/time writes its CPU
        # time and peak memory to stderr.
        EXPANSION_HUNTER_START_SECONDS=$(date +%s.%N)
        /usr/bin/time --verbose ExpansionHunter "${EXPANSION_HUNTER_ARGS[@]}" \
            --threads ~{threads} \
            --resume \
            --reference ~{reference_fasta} \
            --reads ~{cram_filename} \
            --variant-catalog ~{tandem_repeat_catalog} \
            --output-prefix ~{output_prefix}
        log_cost expansion_hunter_seconds \
            "$(awk -v start="$EXPANSION_HUNTER_START_SECONDS" -v end="$(date +%s.%N)" 'BEGIN { printf "%.1f", end - start }')"

        touch stop_checkpoint_uploader
        wait $CHECKPOINT_UPLOADER_PID

        ls -lhrt

        gcloud storage cp ~{output_prefix}.json.gz ~{output_dir}/
        log_cost output_json_bytes "$(stat -c %s ~{output_prefix}.json.gz)"

        # The json.gz is in the bucket, so the checkpoint is no longer needed
        gcloud storage rm "${CHECKPOINT_URL}**" || echo "Could not delete the checkpoint folder $CHECKPOINT_URL"
    >>>

    output {
        String json_path = "~{output_dir}/~{output_prefix}.json.gz"
        # the task's logs, with the COST_LOG lines and /usr/bin/time numbers, for
        # benchmark_expansion_hunter_costs_by_catalog_and_resources.wdl to summarize
        File task_stdout = stdout()
        File task_stderr = stderr()
    }

    runtime {
        docker: docker
        cpu: cpus
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_size_gb} ~{disk_type}"
        preemptible: preemptible_tries
        continueOnReturnCode: !fail_task_if_command_fails
    }
}
