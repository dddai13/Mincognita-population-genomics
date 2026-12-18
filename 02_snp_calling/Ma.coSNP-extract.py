import pysam

# 输入 VCF 文件
mi_vcf_file = "364.renamed.filtered.vcf.gz"  # Mi 群体的 VCF 文件
ma_vcf_file = "Ma.merged.g.vcf.gz"    # Ma 群体的 VCF 文件
output_vcf_file = "Ma_shared_with_Mi.vcf.gz"  # 输出的 VCF 文件

# 打开 VCF 文件
mi_vcf = pysam.VariantFile(mi_vcf_file, "r")  # 读取 Mi 群体 VCF 文件
ma_vcf = pysam.VariantFile(ma_vcf_file, "r")  # 读取 Ma 群体 VCF 文件

# 创建输出 VCF 文件，并使用 Ma 群体 VCF 文件的 header（因为样本和字段是相同的）
out_vcf = pysam.VariantFile(output_vcf_file, "w", header=ma_vcf.header)

# 获取 Mi 群体的位点列表
mi_positions = set()
for rec in mi_vcf.fetch():
    mi_positions.add((rec.chrom, rec.pos))

# 现在从 Ma 群体 VCF 文件中提取对应的位点
for rec in ma_vcf.fetch():
    if (rec.chrom, rec.pos) in mi_positions:
        out_vcf.write(rec)

mi_vcf.close()
ma_vcf.close()
out_vcf.close()

print(f"提取完成，保存为 {output_vcf_file}")
