import os
import glob


samples, = glob_wildcards("{sample}.GRCh38.dragen-germline.cram")


rule all:
  input:
    expand("{sample}_hsmetrics.completed", sample=samples)


rule hsmetrics:
  input:
    "{sample}.GRCh38.dragen-germline.cram"
  output:
    "hsmetrics/{sample}_hsmetrics.txt"
  shell:
    """
      picard CollectHsMetrics \
        -I {input} \
        -O hsmetrics/{wildcards.sample}_hsmetrics.txt \
        -R /drift/users/qin/reference/hg38.fa \
        -BAIT_INTERVALS /drift/users/qin/TWIST/target/hg38/Twist_exome2_hg38_probes.interval_list \
        -TARGET_INTERVALS /drift/users/qin/TWIST/target/hg38/Twist_exome2_hg38_probes.interval_list
    """


rule touch_completed:
  input:
    "hsmetrics/{sample}_hsmetrics.txt",
  output:
    "{sample}_hsmetrics.completed"
  shell:
    "touch {output}"
