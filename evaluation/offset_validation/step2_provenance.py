"""Offset validation, step 2: assembly provenance, download, mapping and gate (PLAN_offset_validation.md, Addendum 2).

  python3 step2_provenance.py provenance --datasets ... --out <dir>          # ENA + NCBI metadata -> provenance.tsv
  python3 step2_provenance.py fetch      --out <dir>                          # matched assemblies from NCBI genomes FTP
  python3 step2_provenance.py map        --out <dir> --sjs <SJS repo> --minimap2 <binary>
  python3 step2_provenance.py gate       --out <dir> --sjs <SJS repo>         # -> gate.tsv
"""
import argparse, csv, gzip, io, os, re, subprocess, sys, time, urllib.parse, urllib.request

ENA = "https://www.ebi.ac.uk/ena/portal/api/search"
NCBI_FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
STUDY = "PRJEB6403"


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(3 * (i + 1))
    raise RuntimeError("%s: %s" % (url, err))


def ena(result, ds, fields):
    num = ds[4:]
    q = 'strain="NCTC%s" OR strain="NCTC %s"' % (num, num)
    url = ENA + "?" + urllib.parse.urlencode(dict(result=result, query=q, fields=",".join(fields), format="tsv", limit=0))
    txt = get(url).decode()
    rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
    return rows


def ncbi_dir(acc_version_name):
    acc = acc_version_name.split("_")[0] + "_" + acc_version_name.split("_")[1]
    digits = acc.split("_")[1].split(".")[0]
    return "%s/%s/%s/%s/%s/%s" % (NCBI_FTP, acc[:3], digits[0:3], digits[3:6], digits[6:9], acc_version_name)


def find_ncbi_version(acc):
    digits = acc.split("_")[1]
    base = "%s/%s/%s/%s/%s/" % (NCBI_FTP, acc[:3], digits[0:3], digits[3:6], digits[6:9])
    html = get(base).decode()
    names = sorted(set(re.findall(r'href="(%s\.\d+_[^"/]+)/"' % re.escape(acc), html)))
    return names


def provenance(a):
    os.makedirs(a.out, exist_ok=True)
    out = []
    for ds in a.datasets:
        asm = ena("assembly", ds, ["accession", "assembly_name", "scientific_name", "strain", "study_accession", "sample_accession",
                                   "assembly_level"])
        runs = ena("read_run", ds, ["run_accession", "sample_accession", "study_accession", "instrument_platform", "instrument_model"])
        pb = [r for r in runs if r["instrument_platform"] == "PACBIO_SMRT" and r["study_accession"] == STUDY]
        pb_samples = sorted({r["sample_accession"] for r in pb})
        asm_study = [r for r in asm if r["study_accession"] == STUDY]
        rec = dict(dataset=ds, ena_assemblies=";".join(r["accession"] for r in asm), ena_assembly_studies=";".join(r["study_accession"] for r in asm),
                   pacbio_samples_in_study=";".join(pb_samples), pacbio_runs_in_study=";".join(r["run_accession"] for r in pb),
                   pacbio_models=";".join(sorted({r["instrument_model"] for r in pb})))
        status, reason, chosen = "unavailable", "", ""
        if len(pb_samples) != 1:
            reason = "PacBio samples for this strain in %s: %d" % (STUDY, len(pb_samples))
        else:
            same = [r for r in asm_study if r["sample_accession"] == pb_samples[0]]
            if len(same) != 1:
                reason = "assemblies in %s on the PacBio sample: %d" % (STUDY, len(same))
            else:
                chosen = same[0]["accession"]
                rec.update(scientific_name=same[0]["scientific_name"], ena_level=same[0]["assembly_level"], sample=pb_samples[0])
                names = find_ncbi_version(chosen)
                if not names:
                    reason = "not found on NCBI genomes FTP"
                else:
                    name = names[-1]  # latest version
                    rep = get("%s/%s_assembly_report.txt" % (ncbi_dir(name), name)).decode()
                    bios = re.search(r"# BioSample:\s*(\S+)", rep)
                    strain = re.search(r"# Infraspecific name:\s*strain=(.+)", rep)
                    level = re.search(r"# Assembly level:\s*(.+)", rep)
                    nseq = sum(1 for l in rep.splitlines() if l and not l.startswith("#"))
                    rec.update(ncbi_name=name, ncbi_versions=";".join(names), ncbi_biosample=bios.group(1) if bios else "",
                               ncbi_strain=strain.group(1).strip() if strain else "", ncbi_level=level.group(1).strip() if level else "",
                               ncbi_sequences=nseq)
                    st = (strain.group(1).strip().replace(" ", "") if strain else "")
                    if not bios or bios.group(1) != pb_samples[0]:
                        reason = "NCBI BioSample differs (%s)" % (bios.group(1) if bios else "none")
                    elif st != ds:
                        reason = "NCBI strain differs (%s)" % st
                    else:
                        status = "matched"
        rec.update(status=status, reason=reason, assembly=chosen)
        out.append(rec)
        print(ds, status, reason, flush=True)
    cols = []
    for r in out:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(os.path.join(a.out, "provenance.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in out:
            w.writerow(r)


def matched(a):
    return [r for r in csv.DictReader(open(os.path.join(a.out, "provenance.tsv")), delimiter="\t") if r["status"] == "matched"]


def fetch(a):
    d = os.path.join(a.out, "assemblies"); os.makedirs(d, exist_ok=True)
    for r in matched(a):
        f = os.path.join(d, r["dataset"] + ".fna.gz")
        if os.path.exists(f):
            continue
        data = get("%s/%s_genomic.fna.gz" % (ncbi_dir(r["ncbi_name"]), r["ncbi_name"]))
        open(f, "wb").write(data)
        print(r["dataset"], len(data), flush=True)


def fasta_gc_len(path, gz):
    op = gzip.open if gz else open
    gc = tot = nseq = 0
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                nseq += 1
                continue
            s = line.strip().upper()
            tot += len(s); gc += s.count("G") + s.count("C")
    return gc / max(tot, 1), tot, nseq


def map_(a):
    d = os.path.join(a.out, "maps"); os.makedirs(d, exist_ok=True)
    for r in matched(a):
        ds = r["dataset"]
        paf = os.path.join(d, ds + ".paf.gz")
        if os.path.exists(paf):
            continue
        ref = os.path.join(a.out, "assemblies", ds + ".fna.gz")
        reads = os.path.join(a.sjs, "filtered_fasta", ds + "_reads.fasta")
        cmd = "%s -x map-pb -c --secondary=yes -N 50 -p 0.5 -t 2 %s %s 2>/dev/null | gzip > %s.tmp && mv %s.tmp %s" % (
            a.minimap2, ref, reads, paf, paf, paf)
        subprocess.run(cmd, shell=True, check=True)
        print(ds, "mapped", flush=True)


def gate(a):
    import numpy as np
    rows = []
    for r in csv.DictReader(open(os.path.join(a.out, "provenance.tsv")), delimiter="\t"):
        ds = r["dataset"]
        rec = dict(dataset=ds, provenance=r["status"], reason=r["reason"], assembly=r.get("ncbi_name", ""))
        if r["status"] == "matched":
            agc, alen, aseq = fasta_gc_len(os.path.join(a.out, "assemblies", ds + ".fna.gz"), True)
            rgc, _, nreads = fasta_gc_len(os.path.join(a.sjs, "filtered_fasta", ds + "_reads.fasta"), False)
            names, ident = {}, []
            with gzip.open(os.path.join(a.out, "maps", ds + ".paf.gz"), "rt") as fh:
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if "tp:A:P" not in p[12:]:
                        continue
                    qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
                    names[p[0]] = max(names.get(p[0], 0), (qe - qs) / qlen)
                    ident.append(int(p[9]) / int(p[10]))
            cov50 = sum(1 for v in names.values() if v >= 0.5) / nreads
            mid = float(np.median(ident)) if ident else 0.0
            ok = cov50 >= 0.90 and mid >= 0.75 and abs(rgc - agc) <= 0.02
            rec.update(assembly_length=alen, assembly_sequences=aseq, assembly_gc=round(agc, 4), reads_gc=round(rgc, 4),
                       reads=nreads, share_reads_primary_cov50=round(cov50, 4), median_primary_identity=round(mid, 4),
                       gate="pass" if ok else "fail", status="available" if ok else "unavailable")
        else:
            rec.update(gate="", status="unavailable")
        rows.append(rec)
        print(ds, rec.get("status"), rec.get("share_reads_primary_cov50", ""), rec.get("median_primary_identity", ""), flush=True)
    cols = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(os.path.join(a.out, "gate.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["provenance", "fetch", "map", "gate"])
    ap.add_argument("--datasets", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sjs")
    ap.add_argument("--minimap2")
    a = ap.parse_args()
    {"provenance": provenance, "fetch": fetch, "map": map_, "gate": gate}[a.cmd](a)
