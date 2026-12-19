#!/usr/bin/env python3
"""Cron-friendly Somalier relatedness screening of completed Twist-exome runs.

Requires somalier on PATH (or --somalier), Python 3, and SMTP relay.
Processes *.GRCh38.dragen-germline.hard-filtered.gvcf.gz in blood-samples.
"""
import argparse
import csv
import fcntl
import logging
from pathlib import Path
import shutil
import smtplib
import subprocess
import sys
from email.message import EmailMessage

TRIGGER = "twist-exom-dragen-blood-pipeline.completed"
PATTERN = "*.GRCh38.dragen-germline.hard-filtered.gvcf.gz"

def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path("/drift/panel/twist-exom"))
    p.add_argument("--run", type=Path, help="Process only this run: folder name relative to --root or absolute path")
    p.add_argument("--sites", type=Path, default=Path("/drift/users/qin/software/somalier/sites.hg38.vcf.gz"))
    p.add_argument("--reference", "-f", type=Path, default=Path("/drift/users/qin/reference/hg38.fa"))
    p.add_argument("--somalier", default="somalier")
    p.add_argument("--email", required=True, action="append", metavar="ADDRESS[,ADDRESS...]",
                   help="Recipient(s); comma-separated or repeat --email")
    p.add_argument("--sender", help="Sender address permitted by your IT relay (default: --email)")
    p.add_argument("--smtp-host", default="SMTPRELAY.rsyd.net")
    p.add_argument("--smtp-port", type=int, default=25)
    p.add_argument("--test-email", action="store_true", help="Send a test message without running Somalier")
    p.add_argument("--threshold", type=float, default=0.20)
    p.add_argument("--min-sites", type=int, default=1000)
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--force", action="store_true", help="Rerun and possibly resend alerts")
    args = p.parse_args()
    args.email = list(dict.fromkeys(
        address.strip() for entry in args.email for address in entry.split(",") if address.strip()
    ))
    if not args.email:
        p.error("At least one non-empty email recipient is required")
    return args

def command(cmd):
    logging.info("Running: %s", " ".join(map(str, cmd)))
    subprocess.run(list(map(str, cmd)), check=True)

def pairs_read(path, threshold, min_sites):
    results = []
    with path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("Empty Somalier pairs output")
        reader.fieldnames = [s.lstrip("#") for s in reader.fieldnames]
        required = {"sample_a", "sample_b", "relatedness", "n"}
        if not required.issubset(reader.fieldnames):
            raise ValueError(f"Missing columns: {required - set(reader.fieldnames)}")
        for row in reader:
            if not row["relatedness"] or not row["n"]:
                continue
            score = float(row["relatedness"])
            sites = int(float(row["n"]))
            if score >= threshold and sites >= min_sites:
                results.append({
                    "sample_a": row["sample_a"],
                    "sample_b": row["sample_b"],
                    "relatedness": score,
                    "n": sites,
                    "ibs0": row.get("ibs0", ""),
                })
    return sorted(results, key=lambda x: x["relatedness"], reverse=True)

def notify(args, run, matches, output):
    msg = EmailMessage()
    msg["To"] = ", ".join(args.email)
    msg["From"] = args.sender or args.email[0]
    msg["Subject"] = f"[Somalier] {run.name}: {len(matches)} potentially related pair(s)"
    lines = [
        f"Run: {run.name}",
        f"Relatedness threshold: {args.threshold}",
        f"Minimum compared sites (n): {args.min_sites}",
        "",
        "sample_a\tsample_b\trelatedness\tn\tibs0",
    ]
    lines += [
        f'{r["sample_a"]}\t{r["sample_b"]}\t{r["relatedness"]:.3f}\t{r["n"]}\t{r["ibs0"]}'
        for r in matches
    ]
    lines += ["", f"Full results: {output / 'somalier.pairs.tsv'}",
              "Potential relatedness is a screening finding, not confirmed identity or kinship."]
    msg.set_content("\n".join(lines))
    send_email(args, msg)

def send_email(args, msg):
    # IT-whitelisted SMTP relay: no SendGrid key, SMTP AUTH or STARTTLS.
    with smtplib.SMTP(args.smtp_host, args.smtp_port, timeout=30) as smtp:
        smtp.ehlo()
        smtp.send_message(msg)

def test_email(args):
    msg = EmailMessage()
    msg["To"] = ", ".join(args.email)
    msg["From"] = args.sender or args.email[0]
    msg["Subject"] = "[Somalier] SMTP relay test"
    msg.set_content("Test email from the Somalier monitoring script. No sample data included.")
    send_email(args, msg)
    logging.info("Test email accepted by SMTP relay for %s", ", ".join(args.email))

def process(args, run):
    if not (run / TRIGGER).is_file():
        logging.info("Skipping %s: trigger absent", run.name)
        return
    blood = run / "blood-samples"
    if not blood.is_dir():
        logging.warning("Skipping %s: blood-samples missing", run.name)
        return
    inputs = sorted(blood.glob(PATTERN))
    output = run / "somalier-relatedness-check"
    completed = output / "check.completed"
    email_sent = output / "email.sent"
    if completed.exists() and not args.force and (email_sent.exists() or not (output / "related_pairs.tsv").exists() or not pairs_read(output / "somalier.pairs.tsv", args.threshold, args.min_sites)):
        logging.info("Skipping %s: already completed", run.name)
        return
    if len(inputs) < 2:
        logging.warning("Skipping %s: only %d GVCF(s)", run.name, len(inputs))
        return
    if args.dry_run:
        logging.info("DRY RUN %s: %d GVCFs, output=%s", run.name, len(inputs), output)
        for f in inputs:
            logging.info("  extract: %s", f)
        logging.info("  relate, filter threshold=%s, email=%s if related pairs found",
                     args.threshold, ", ".join(args.email))
        return
    if not shutil.which(args.somalier):
        raise RuntimeError(f"Cannot find Somalier executable: {args.somalier}")
    if not args.sites.is_file() or not args.reference.is_file():
        raise FileNotFoundError(f"Check sites={args.sites} and reference={args.reference}")
    output.mkdir(exist_ok=True)
    with (output / ".lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            logging.info("Skipping %s: another instance is processing it", run.name)
            return
        if completed.exists() and not args.force:
            matches = pairs_read(output / "somalier.pairs.tsv", args.threshold, args.min_sites)
            if matches and not email_sent.exists():
                notify(args, run, matches, output)
                email_sent.write_text("Email submitted to SMTP server\n")
                logging.info("%s: pending alert emailed without rerunning Somalier", run.name)
            return
        if args.force and email_sent.exists():
            email_sent.unlink()
        extracted = output / "extracted"
        extracted.mkdir(exist_ok=True)
        # On a forced rerun, avoid mixing obsolete .somalier outputs with current samples.
        for old in extracted.glob("*.somalier"):
            old.unlink()
        for gvcf in inputs:
            command([args.somalier, "extract", "-d", extracted, "-s", args.sites,
                     "-f", args.reference, gvcf])
        somalier_files = sorted(extracted.glob("*.somalier"))
        if len(somalier_files) != len(inputs):
            raise RuntimeError(f"{run.name}: expected {len(inputs)} .somalier files, "
                               f"found {len(somalier_files)}")
        # Run in output directory so default prefix is output/somalier.
        logging.info("Running somalier relate for %s", run.name)
        subprocess.run([str(args.somalier), "relate", *map(str, somalier_files)],
                       cwd=output, check=True)
        pairs = output / "somalier.pairs.tsv"
        if not pairs.is_file():
            raise FileNotFoundError(f"Missing {pairs}")
        matches = pairs_read(pairs, args.threshold, args.min_sites)
        with (output / "related_pairs.tsv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=["sample_a", "sample_b",
                                     "relatedness", "n", "ibs0"], delimiter="\t")
            writer.writeheader()
            writer.writerows(matches)
        # Mark analysis complete before attempting email; SMTP failures must not
        # cause extraction/relatedness analysis to repeat on the next cron run.
        completed.write_text(f"threshold={args.threshold}\nmin_sites={args.min_sites}\n"
                             f"related_pairs={len(matches)}\n")
        if matches:
            notify(args, run, matches, output)
            email_sent.write_text("Email submitted to SMTP server\n")
            logging.warning("%s: emailed %d related pairs", run.name, len(matches))
        else:
            logging.info("%s: no related pairs detected", run.name)

def main():
    args = arguments()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.test_email:
        try:
            test_email(args)
            return 0
        except Exception:
            logging.exception("SMTP relay test failed")
            return 1
    if args.run:
        run = args.run if args.run.is_absolute() else args.root / args.run
        if not run.is_dir():
            logging.error("Run folder does not exist: %s", run)
            return 2
        runs = [run]
    else:
        runs = sorted(p for p in args.root.iterdir() if p.is_dir() and (p / TRIGGER).is_file())
    failed = 0
    for run in runs:
        try:
            process(args, run)
        except Exception:
            logging.exception("Failed: %s", run)
            failed += 1
    return 1 if failed else 0

if __name__ == "__main__":
    sys.exit(main())



