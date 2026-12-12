#!/usr/bin/env python3

import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad
import sys
import os
from scipy import stats

print("="*60)
print("为drugreflector生成正确的input.h5ad文件")
print("方向: Treat vs Control (Treat相对于Control)")
print("="*60)

# 检查输入文件
input_file = 'merge.normalize.txt'
if not os.path.exists(input_file):
    print(f"错误: 找不到输入文件 {input_file}")
    print(f"当前目录内容: {os.listdir('.')}")
    sys.exit(1)

print(f"\n找到输入文件: {input_file}")

# 1. 读取数据
print("\n1. 读取merge.normalize.txt文件...")
try:
    df = pd.read_csv(input_file, sep='\t', index_col=0)
    print(f"   数据维度: {df.shape}")
    print(f"   基因数量: {df.shape[0]}")
    print(f"   样本数量: {df.shape[1]}")
except Exception as e:
    print(f"   读取文件失败: {e}")
    sys.exit(1)

# 2. 识别样本分组
print("\n2. 识别样本分组...")

# 获取对照组和疾病组样本
control_samples = [col for col in df.columns if '_Control' in col]
treat_samples = [col for col in df.columns if '_Treat' in col]

print(f"   对照组 (Control) 样本数: {len(control_samples)}")
print(f"   疾病组 (Treat) 样本数: {len(treat_samples)}")

if len(control_samples) == 0 or len(treat_samples) == 0:
    print("错误: 缺少对照组或疾病组样本!")
    sys.exit(1)

# 3. 提取两组数据
print("\n3. 提取对照组和疾病组数据...")
control_data = df[control_samples].values.T  # 转置为 样本×基因
treat_data = df[treat_samples].values.T      # 转置为 样本×基因

print(f"   对照组数据形状: {control_data.shape} (样本数={control_data.shape[0]}, 基因数={control_data.shape[1]})")
print(f"   疾病组数据形状: {treat_data.shape} (样本数={treat_data.shape[0]}, 基因数={treat_data.shape[1]})")

# 4. 实现drugreflector的v-score计算函数
print("\n4. 实现drugreflector的v-score计算函数...")

def compute_vscore_two_groups_exact(control, treat):
    """
    完全匹配drugreflector的compute_vscore_two_groups函数
    计算 Treat vs Control 的v-score
    
    V-score = (mean_treat - mean_control) / (sqrt(var_treat + var_control) + (var_treat + var_control == 0))
    其中var是总体方差 (ddof=0)
    """
    control = np.asarray(control)
    treat = np.asarray(treat)
    
    mean_control = np.mean(control)
    mean_treat = np.mean(treat)
    var_control = np.var(control, ddof=0)  # 总体方差，除以n
    var_treat = np.var(treat, ddof=0)  # 总体方差，除以n
    
    # 防止除零：如果var1+var2=0，denominator = 0 + True = 1
    denominator = np.sqrt(var_control + var_treat) + (var_control + var_treat == 0)
    vscore = (mean_treat - mean_control) / denominator
    
    return vscore

def compute_vscores_vectorized(control_data, treat_data):
    """
    向量化计算所有基因的v-score (Treat vs Control)
    
    参数:
    control_data: 对照组数据，形状为 (n_control_samples, n_genes)
    treat_data: 疾病组数据，形状为 (n_treat_samples, n_genes)
    
    返回:
    vscores: 每个基因的v-score数组 (正值表示Treat中上调)
    """
    # 计算均值和方差
    mean_control = np.mean(control_data, axis=0)
    mean_treat = np.mean(treat_data, axis=0)
    var_control = np.var(control_data, axis=0, ddof=0)
    var_treat = np.var(treat_data, axis=0, ddof=0)
    
    # 向量化的v-score计算
    denominator = np.sqrt(var_control + var_treat) + (var_control + var_treat == 0)
    vscores = (mean_treat - mean_control) / denominator
    
    return vscores

# 5. 计算v-score
print("\n5. 计算所有基因的v-score (Treat vs Control)...")
print(f"   比较: Treat (疾病组) vs Control (对照组)")
print(f"   正值表示在Treat组中上调，负值表示在Treat组中下调")

# 向量化计算
vscores = compute_vscores_vectorized(control_data, treat_data)

print(f"\n   v-score统计:")
print(f"   基因数量: {len(vscores)}")
print(f"   范围: [{vscores.min():.6f}, {vscores.max():.6f}]")
print(f"   均值: {vscores.mean():.6f}")
print(f"   中位数: {np.median(vscores):.6f}")

# 显示上调最高的基因 (Treat中高表达)
gene_names = df.index.tolist()
vscores_series = pd.Series(vscores, index=gene_names, name="Treat_vs_Control")

print(f"\n   Treat组中上调最高的10个基因 (Treat vs Control):")
for gene, score in vscores_series.nlargest(10).items():
    print(f"     {gene}: {score:.6f} (在Treat中上调)")

# 显示下调最高的基因 (Treat中低表达)
print(f"\n   Treat组中下调最高的10个基因 (Treat vs Control):")
for gene, score in vscores_series.nsmallest(10).items():
    print(f"     {gene}: {score:.6f} (在Treat中下调)")

# 6. 验证与单个基因函数的一致性
print("\n6. 验证计算准确性...")
test_gene_idx = 0
test_gene = gene_names[test_gene_idx]

# 使用单个基因函数计算
vscore_single = compute_vscore_two_groups_exact(
    control_data[:, test_gene_idx], 
    treat_data[:, test_gene_idx]
)

print(f"   测试基因: {test_gene}")
print(f"   对照组均值: {np.mean(control_data[:, test_gene_idx]):.6f}")
print(f"   疾病组均值: {np.mean(treat_data[:, test_gene_idx]):.6f}")
print(f"   向量化计算结果: {vscores[test_gene_idx]:.6f}")
print(f"   单个函数计算结果: {vscore_single:.6f}")
print(f"   差异: {abs(vscores[test_gene_idx] - vscore_single):.10f}")

# 7. 创建正确的AnnData对象（用于drugreflector）
print("\n7. 创建drugreflector所需的AnnData对象...")

# drugreflector期望：1个样本（v-score向量），基因作为变量
# 形状应为 (1, n_genes)
vscores_matrix = vscores.reshape(1, -1)

# 创建AnnData对象 - 使用正确的名称 "Treat_vs_Control"
adata_vscores = ad.AnnData(
    X=vscores_matrix,
    obs=pd.DataFrame(
        index=["Treat_vs_Control"],  # 正确的名称：Treat相对于Control
        data={
            "comparison": "Treat_vs_Control",
            "reference": "Control",
            "comparison_group": "Treat"
        }
    ),
    var=pd.DataFrame(
        index=gene_names,
        data={
            "gene_symbol": gene_names
        }
    )
)

print(f"   创建的AnnData对象形状: {adata_vscores.shape}")
print(f"   观察值数量: {adata_vscores.n_obs} (应该为1)")
print(f"   基因数量: {adata_vscores.n_vars}")
print(f"   观察值名称: {adata_vscores.obs_names.tolist()}")  # 应该是 ["Treat_vs_Control"]
print(f"   比较方向: {adata_vscores.obs['comparison'].values[0]}")
print(f"   参考组: {adata_vscores.obs['reference'].values[0]}")
print(f"   比较组: {adata_vscores.obs['comparison_group'].values[0]}")
print(f"   前5个基因: {adata_vscores.var_names[:5].tolist()}")

# 8. 保存为h5ad文件
print("\n8. 保存为input.h5ad文件...")
output_file = 'input.h5ad'
try:
    adata_vscores.write(output_file)
    print(f"   文件已保存: {output_file}")
    print(f"   文件大小: {os.path.getsize(output_file) / (1024*1024):.2f} MB")
except Exception as e:
    print(f"   保存文件失败: {e}")
    sys.exit(1)

# 9. 验证保存的文件
print("\n9. 验证保存的文件...")
try:
    adata_check = sc.read_h5ad(output_file)
    print(f"   加载的数据形状: {adata_check.shape}")
    print(f"   数据类型: {type(adata_check.X)}")
    print(f"   数据范围: [{adata_check.X.min():.6f}, {adata_check.X.max():.6f}]")
    print(f"   观察值名称: {adata_check.obs_names.tolist()}")  # 应该是 ["Treat_vs_Control"]
    print(f"   比较方向: {adata_check.obs['comparison'].values[0]}")
    print(f"   前5个基因: {adata_check.var_names[:5].tolist()}")
    print(f"   前5个v-score值: {adata_check.X[0, :5]}")
    
    # 验证方向
    if "Treat_vs_Control" in adata_check.obs_names:
        print("   ✓ 观察值名称正确: Treat_vs_Control")
    else:
        print("   ✗ 观察值名称错误!")
except Exception as e:
    print(f"   验证失败: {e}")

# 10. 保存文本结果（便于查看）
print("\n10. 保存v-score结果到文本文件...")
results_df = pd.DataFrame({
    'gene': gene_names,
    'v_score_Treat_vs_Control': vscores,
    'mean_control': np.mean(control_data, axis=0),
    'mean_treat': np.mean(treat_data, axis=0)
})
results_df = results_df.sort_values('v_score_Treat_vs_Control', ascending=False)
results_df.to_csv('vscore.txt', sep='\t', index=False, float_format='%.6f')
print(f"   结果已保存到: vscore.txt")
print(f"   文件包含 {len(results_df)} 个基因的v-score (Treat vs Control)")

# 11. 生成统计报告
print("\n11. 生成统计报告...")

# 统计不同阈值的基因数
up_genes_05 = np.sum(vscores > 0.5)
down_genes_05 = np.sum(vscores < -0.5)
up_genes_1 = np.sum(vscores > 1.0)
down_genes_1 = np.sum(vscores < -1.0)

print(f"""
统计报告 (Treat vs Control):
==========
原始数据信息:
  - 总样本数: {df.shape[1]}
  - 对照组样本 (Control): {len(control_samples)}
  - 疾病组样本 (Treat): {len(treat_samples)}
  - 总基因数: {df.shape[0]}

v-score统计 (正值表示在Treat中上调):
  - 基因数量: {len(vscores)}
  - 范围: [{vscores.min():.6f}, {vscores.max():.6f}]
  - 均值: {vscores.mean():.6f}
  - 中位数: {np.median(vscores):.6f}
  - 标准差: {np.std(vscores):.6f}

基因分类:
  - v-score > 0.5 (Treat中上调): {up_genes_05} 个基因
  - v-score < -0.5 (Treat中下调): {down_genes_05} 个基因
  - v-score > 1.0 (显著上调): {up_genes_1} 个基因
  - v-score < -1.0 (显著下调): {down_genes_1} 个基因

Top 5 上调基因 (Treat中高表达):
{vscores_series.nlargest(5).to_string()}

Top 5 下调基因 (Treat中低表达):
{vscores_series.nsmallest(5).to_string()}

输出文件:
  - input.h5ad: 可用于drugreflector的AnnData对象 (观察值名称: Treat_vs_Control)
  - vscore_results_Treat_vs_Control.txt: 文本格式的v-score结果

""")

print("\n" + "="*60)
print("处理完成！现在可以运行drugreflector预测")
print("="*60)
print("注意: v-score正值表示在Treat组中表达更高，负值表示在Control组中表达更高")