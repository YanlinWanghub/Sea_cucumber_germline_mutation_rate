#!/usr/bin/env python3
import argparse
import gzip

def safe_int(s: str):
    if s == "." or s == "":
        return None
    try:
        return int(s)
    except ValueError:
        return None

def parse_ad(ad_txt):
    if not isinstance(ad_txt, str):
        return None
    if ad_txt == ".":
        return None
    seg = ad_txt.split(",")
    if len(seg) != 2:
        return None
    r = safe_int(seg[0])
    a = safe_int(seg[1])
    if r is None or a is None:
        return None
    return [r, a]

def main():
    parser = argparse.ArgumentParser(description="DNM fine filtering script for DeepVariant candidates")
    parser.add_argument("-i", "--invcf", required=True, help="Input candidate DNM vcf.gz")
    parser.add_argument("-o", "--outbed", required=True, help="Output filtered BED (0-based)")
    parser.add_argument("--female-parent", required=True, help="Female parent sample name in VCF header, e.g. F1 / F2")
    parser.add_argument("--male-parent", required=True, help="Male parent sample name in VCF header, e.g. M1 / M2")
    parser.add_argument("--low-female", type=float, required=True)
    parser.add_argument("--high-female", type=float, required=True)
    parser.add_argument("--low-male", type=float, required=True)
    parser.add_argument("--high-male", type=float, required=True)
    parser.add_argument("--low-off", type=float, required=True)
    parser.add_argument("--high-off", type=float, required=True)
    parser.add_argument("--offspring-sample", required=True, help="Offspring sample ID in VCF header, e.g. 1-2")
    args = parser.parse_args()

    fin = gzip.open(args.invcf, "rt") if args.invcf.endswith(".gz") else open(args.invcf, "rt")
    fout = open(args.outbed, "w")

    for line in fin:
        line = line.strip()
        if not line:
            continue
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header = line.split("\t")
            try:
                idx_female = header.index(args.female_parent)
                idx_male = header.index(args.male_parent)
                idx_off = header.index(args.offspring_sample)
            except ValueError as e:
                print(f"ERROR: sample not found in VCF header: {e}")
                print("Sample list in VCF:", header[9:])
                exit(1)
            continue

        parts = line.split("\t")
        chrom = parts[0]
        pos = int(parts[1])
        fmt_str = parts[8]
        female_str = parts[idx_female]
        male_str = parts[idx_male]
        off_str = parts[idx_off]
        fmt_list = fmt_str.split(":")

        try:
            idx_AD = fmt_list.index("AD")
            idx_GQ = fmt_list.index("GQ")
            idx_DP = fmt_list.index("DP")
        except ValueError:
            continue

        female_dat = female_str.split(":")
        male_dat = male_str.split(":")
        off_dat = off_str.split(":")

        female_ad_text = female_dat[idx_AD]
        female_gq = safe_int(female_dat[idx_GQ])
        female_dp = safe_int(female_dat[idx_DP])

        male_ad_text = male_dat[idx_AD]
        male_gq = safe_int(male_dat[idx_GQ])
        male_dp = safe_int(male_dat[idx_DP])

        off_ad_text = off_dat[idx_AD]
        off_gq = safe_int(off_dat[idx_GQ])
        off_dp = safe_int(off_dat[idx_DP])

        if None in (female_gq, male_gq, off_gq, female_dp, male_dp, off_dp):
            continue

        female_ad = parse_ad(female_ad_text)
        male_ad = parse_ad(male_ad_text)
        off_ad = parse_ad(off_ad_text)

        if female_ad is None or male_ad is None or off_ad is None:
            continue

        cond1 = (female_ad[1] <= 0) and (male_ad[1] <= 0)
        cond2 = female_gq > 20 and male_gq > 20 and off_gq > 20
        cond3 = (args.low_female <= female_dp <= args.high_female) and \
                (args.low_male <= male_dp <= args.high_male) and \
                (args.low_off <= off_dp <= args.high_off)

        off_ref, off_alt = off_ad[0], off_ad[1]
        total = off_ref + off_alt
        if total == 0:
            cond4 = False
        else:
            balance = off_alt / total
            cond4 = 0.3 <= balance <= 0.7

        if cond1 and cond2 and cond3 and cond4:
            bed_start = pos - 1
            bed_end = pos
            fout.write(f"{chrom}\t{bed_start}\t{bed_end}\n")

    fin.close()
    fout.close()
    print(f"Filter complete. Output: {args.outbed}")

if __name__ == "__main__":
    main()

