# 新增：屏蔽隐式修改索引警告
import warnings
warnings.filterwarnings("ignore", category=FutureWarning, message="Transforming to str index")

import scanpy as sc
import pandas as pd
import numpy as np
from scipy.sparse import coo_matrix
import os

# 当前目录读取文件
count_csv = "sparse_counts.csv"
gene_csv = "gene_anno.csv"
cell_csv = "cell_meta.csv"

# 检查文件完整性
for f in [count_csv, gene_csv, cell_csv]:
    if not os.path.exists(f):
        print(f"缺失文件：{f}，请重新运行R脚本！")
        exit()

# 读取数据
count_df = pd.read_csv(count_csv)
gene_info = pd.read_csv(gene_csv)
cell_info = pd.read_csv(cell_csv, index_col=0)

# 强制转字符串索引，从根源消除警告
gene_info.index = gene_info["gene_symbol"].astype(str)
cell_info.index = cell_info.index.astype(str)

# 🔍 检查细胞类型分布
print("=" * 50)
print("📊 细胞类型分布：")
print(cell_info["Type"].value_counts())
print("=" * 50)

# 构建基因、细胞索引
all_genes = gene_info["gene_symbol"].values
all_cells = cell_info.index.values
gene2idx = {g:i for i,g in enumerate(all_genes)}
cell2idx = {c:i for i,c in enumerate(all_cells)}

# 过滤有效基因/细胞
count_df = count_df[count_df["gene_symbol"].isin(gene2idx)]
count_df = count_df[count_df["cell_id"].isin(cell2idx)]

# 构建稀疏矩阵并转CSR
i = count_df["gene_symbol"].map(gene2idx).values
j = count_df["cell_id"].map(cell2idx).values
data = count_df["count"].values
coo_mat = coo_matrix((data, (i, j)), shape=(len(all_genes), len(all_cells)))
csr_mat = coo_mat.tocsr()

# 生成标准h5ad的文件
adata = sc.AnnData(X=csr_mat.T, obs=cell_info, var=gene_info)

# 适配Geneformer要求1：新增ensembl_id列
adata.var["ensembl_id"] = adata.var["ensembl_gene_id"]

# 适配Geneformer要求2：计算每个细胞总UMI，添加n_counts列
adata.obs["n_counts"] = np.array(adata.X.sum(axis=1)).flatten()

# 🔍 确认Type列存在且包含Control/Disease
if "Type" not in adata.obs.columns:
    print("⚠️ 警告：obs中没有'Type'列！请检查cell_meta.csv")
    print("   可用列名：", adata.obs.columns.tolist())
else:
    print("✅ 'Type'列存在，状态值：", adata.obs["Type"].unique().tolist())

# 设置基因行名为ENSG编号
adata.var_names = adata.var["ensembl_gene_id"].values

# 🔍 保存前检查
print(f"✅ 数据概况：")
print(f"   细胞数：{adata.n_obs}")
print(f"   基因数：{adata.n_vars}")
print(f"   Type列唯一值：{adata.obs['Type'].unique().tolist() if 'Type' in adata.obs.columns else '不存在'}")

# 保存文件
adata.write_h5ad("ensembl_input.h5ad", compression="gzip")
print("✅ h5ad生成完成：ensembl_input.h5ad")
print("✅ 已自动补充ensembl_id与n_counts列")
print("\n📌 下一步：使用Geneformer的TranscriptomeTokenizer对h5ad进行分词")
print("📌 状态定义：start_state='Disease', goal_state='Control'")
