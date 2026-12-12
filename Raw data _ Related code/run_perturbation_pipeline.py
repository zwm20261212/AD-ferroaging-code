"""
脚本：run_perturbation_pipeline.py
功能：全基因组扰动筛选完整流程
"""

import warnings
import os
import shutil
import pickle
import torch
import datetime
import numpy as np
import pandas as pd

# ============================================================
# ⚙️ 配置参数（修改这里即可）
# ============================================================

# ----- 扰动类型选择（二选一：delete / overexpress） -----
PERTURB_TYPE = "delete"    # delete=基因敲除；overexpress=基因过表达

# ----- Step 1: Tokenize 参数 -----
H5AD_PATH = "."                              # h5ad文件所在目录
TOKEN_OUT_DIR = "perturb.Tokenized_data"     # 分词输出目录
TOKEN_PREFIX = "disease_cells"               # 分词输出前缀

# ----- Step 2-4: 通用参数 -----
MODEL_PATH = "Geneformer-V1-10M"             # 选择训练模型
OUT_DIR = "perturb.Result"                   # 所有结果输出目录
# 根据扰动类型自动区分输出文件前缀，防止覆盖
PERTURB_PREFIX = f"all_genes_{PERTURB_TYPE}_perturb"         # 扰动结果文件前缀
STATS_PREFIX = f"all_genes_{PERTURB_TYPE}_stats"             # 统计结果文件前缀

# ----- 性能参数 -----
MAX_NCELLS = 1000                            # 分析细胞数（显存不足减小）
FORWARD_BATCH_SIZE = 100                     # 前向传播批次大小（显存不足减小）

# ----- 是否清空旧结果 -----
CLEAN_START = False                          # True=删除旧结果重跑；False=仅允许空输出目录（不支持断点续跑）

# ============================================================
# 以下代码无需修改
# ============================================================

os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore")

from geneformer import TranscriptomeTokenizer, InSilicoPerturber, EmbExtractor, InSilicoPerturberStats


def clean_directories():
    """清空旧的输出目录，确保从头运行"""
    if not CLEAN_START:
        for dir_path in [TOKEN_OUT_DIR, OUT_DIR]:
            if os.path.exists(dir_path) and (
                not os.path.isdir(dir_path) or os.listdir(dir_path)
            ):
                raise RuntimeError(
                    f"输出路径非空或不是目录：{dir_path}。请更换输出目录或先备份旧结果。"
                    "本脚本不支持自动断点续跑。"
                )
        for dir_path in [TOKEN_OUT_DIR, OUT_DIR]:
            os.makedirs(dir_path, exist_ok=True)
        return
    
    print("\n" + "="*60)
    print("🧹 清空旧结果（CLEAN_START=True）")
    print("="*60)
    
    for dir_path in [TOKEN_OUT_DIR, OUT_DIR]:
        if os.path.exists(dir_path):
            print(f"   → 删除: {dir_path}/")
            shutil.rmtree(dir_path)
        os.makedirs(dir_path, exist_ok=True)
        print(f"   → 创建: {dir_path}/")
    
    print("✅ 清空完成，从头运行")


def extract_emb_values(emb):
    """从EmbExtractor返回值中提取嵌入向量"""
    if isinstance(emb, torch.Tensor):
        return emb.cpu().numpy().flatten().tolist()
    elif isinstance(emb, np.ndarray):
        return emb.flatten().tolist()
    elif hasattr(emb, 'iloc'):
        return emb.iloc[0].values.tolist()
    elif hasattr(emb, 'values'):
        return emb.values.tolist()
    else:
        return list(emb)

# ============================================================
# 以下代码无需修改
# ============================================================
def step1_tokenize():
    """Step 1: 将h5ad文件转换为Geneformer的dataset格式"""
    print("\n" + "="*60)
    print("📍 Step 1/4: Tokenize (h5ad → dataset)")
    print("="*60)
    
    dataset_file = os.path.join(TOKEN_OUT_DIR, f"{TOKEN_PREFIX}.dataset")
    
    print(f"   输入目录: {H5AD_PATH}")
    print(f"   输出目录: {TOKEN_OUT_DIR}")
    print(f"   文件前缀: {TOKEN_PREFIX}")
    
    tk = TranscriptomeTokenizer(
        nproc=1,
        chunk_size=512,
        model_version="V1",
        collapse_gene_ids=True,
        custom_attr_name_dict={"Type": "Type"}
    )
    
    tk.tokenize_data(
        H5AD_PATH,
        output_directory=TOKEN_OUT_DIR,
        output_prefix=TOKEN_PREFIX,
        file_format="h5ad"
    )
    
    print(f"✅ 分词完成，序列自动限制2048")
    print(f"   Type列已保留（Control/Disease）")
    return dataset_file

# ============================================================
# 以下代码无需修改
# ============================================================
def step2_extract_state_embs(dataset_file):
    """Step 2: 提取Control和Disease状态的均值嵌入"""
    print("\n" + "="*60)
    print("📍 Step 2/4: 提取状态嵌入 (Control / Disease)")
    print("="*60)
    
    state_emb_file = os.path.join(OUT_DIR, "state_embs_dict.pkl")
    
    embex = EmbExtractor(
        model_type="Pretrained",
        emb_mode="cell",
        cell_emb_style="mean_pool",
        emb_layer=-1,
        forward_batch_size=FORWARD_BATCH_SIZE,
        nproc=1,
        model_version="V1",
        summary_stat="exact_mean"
    )
    
    print("   → 提取 Control 状态...")
    control_emb = embex.extract_embs(
        model_directory=MODEL_PATH,
        input_data_file=dataset_file,
        output_directory=OUT_DIR,
        output_prefix="control_state",
        cell_state={"Type": "Control"}
    )
    
    print("   → 提取 Disease 状态...")
    disease_emb = embex.extract_embs(
        model_directory=MODEL_PATH,
        input_data_file=dataset_file,
        output_directory=OUT_DIR,
        output_prefix="disease_state",
        cell_state={"Type": "Disease"}
    )
    
    control_values = extract_emb_values(control_emb)
    disease_values = extract_emb_values(disease_emb)
    
    print(f"   Control 嵌入维度: {len(control_values)}")
    print(f"   Disease 嵌入维度: {len(disease_values)}")
    
    state_embs_dict = {
        "Control": torch.tensor(control_values),
        "Disease": torch.tensor(disease_values)
    }
    
    with open(state_emb_file, "wb") as f:
        pickle.dump(state_embs_dict, f)
    
    print(f"   ✅ 状态嵌入已保存: {state_emb_file}")
    return state_embs_dict


def step3_perturb_all_genes(dataset_file, state_embs_dict):
    """Step 3: 执行全基因组虚拟敲除/过表达扰动"""
    print("\n" + "="*60)
    print(f"📍 Step 3/4: 全基因组扰动 (perturb_type = {PERTURB_TYPE})")
    print("="*60)
    print(f"   扰动模式说明: {'敲除(删除基因token)' if PERTURB_TYPE == 'delete' else '过表达(基因移至序列头部)'}")
    print(f"   分析 {MAX_NCELLS} 个细胞 × 所有基因")
    print(f"   显存优化: forward_batch_size={FORWARD_BATCH_SIZE}")
    print(f"   开始时间: {datetime.datetime.now().strftime('%H:%M:%S')}")
    
    isp = InSilicoPerturber(
        perturb_type=PERTURB_TYPE,  # 读取顶层配置的扰动类型
        genes_to_perturb="all",
        model_type="Pretrained",
        emb_mode="cell",
        cell_emb_style="mean_pool",
        cell_states_to_model={
            "state_key": "Type",
            "start_state": "Disease",
            "goal_state": "Control",
            "alt_states": []
        },
        state_embs_dict=state_embs_dict,
        max_ncells=MAX_NCELLS,
        emb_layer=-1,
        forward_batch_size=FORWARD_BATCH_SIZE,
        nproc=1,
        model_version="V1",
        clear_mem_ncells=100
    )
    
    isp.perturb_data(
        MODEL_PATH,
        dataset_file,
        OUT_DIR,
        PERTURB_PREFIX
    )
    
    print(f"   ✅ {PERTURB_TYPE}扰动完成! 结束时间: {datetime.datetime.now().strftime('%H:%M:%S')}")


def step4_stats():
    """Step 4: 统计扰动结果，生成候选基因排名"""
    print(f"\n📍 Step 4/4: 统计结果 (perturb_type = {PERTURB_TYPE})")
    # 加载状态嵌入
    state_emb_file = os.path.join(OUT_DIR, "state_embs_dict.pkl")
    if not os.path.exists(state_emb_file):
        raise FileNotFoundError(f"找不到状态嵌入文件: {state_emb_file}")

    with open(state_emb_file, "rb") as f:
        state_embs_dict = pickle.load(f)

    print("=" * 60)
    print("📊 开始统计全基因组扰动结果...")
    print("=" * 60)

    # 初始化统计器
    stats = InSilicoPerturberStats(
        mode="goal_state_shift",              # 计算向Control的位移
        genes_perturbed="all",                # 所有基因
        cell_states_to_model={
            "state_key": "Type",
            "start_state": "Disease",
            "goal_state": "Control",
            "alt_states": []
        },
        model_version="V1"
    )

    stats.get_stats(
        input_data_directory=OUT_DIR,
        null_dist_data_directory=None,
        output_directory=OUT_DIR,
        output_prefix=STATS_PREFIX
    )

    # 读取结果
    result_file = os.path.join(OUT_DIR, f"{STATS_PREFIX}.csv")
    if os.path.exists(result_file):
        df = pd.read_csv(result_file)
        
        print("\n" + "=" * 70)
        print(f"📊 全基因组扰动筛选结果")
        print(f"   总基因数: {len(df)}")
        print("=" * 70)
        
        # 检查列名
        print(f"\n📋 可用列名: {df.columns.tolist()}")
        
        # 查找P值相关列
        pval_col = None
        fdr_col = None
        shift_col = None
        
        for col in df.columns:
            if "pval" in col.lower() and "FDR" not in col:
                pval_col = col
            if "fdr" in col.lower():
                fdr_col = col
            if "shift" in col.lower():
                shift_col = col
        
        if fdr_col and shift_col:
            # 筛选显著基因 (FDR < 0.05)
            sig_df = df[df[fdr_col] < 0.05].copy()
            print(f"\n🎯 显著基因数 (FDR<0.05): {len(sig_df)}")
            
            if len(sig_df) > 0:
                sig_df = sig_df.sort_values(shift_col, ascending=False)
                print(f"\n🏆 Top 20 显著基因（{PERTURB_TYPE}，按模型位移降序）：")
                display_cols = ["Gene_name", shift_col, fdr_col, "N_Detections"]
                display_cols = [c for c in display_cols if c in sig_df.columns]
                print(sig_df[display_cols].head(20).to_string(index=False))
                
                # 保存候选基因
                sig_df.to_csv(os.path.join(OUT_DIR, f"candidate_target_genes_{PERTURB_TYPE}.csv"), index=False)
                print(f"\n💾 候选基因已保存: {OUT_DIR}/candidate_target_genes_{PERTURB_TYPE}.csv")
            else:
                print("\n⚠️ 没有FDR<0.05的基因")
                print("   请结合效应方向、检测细胞数与研究设计解释结果。")
                print("\n📊 显示Top 20（按位移排序）：")
                top20 = df.sort_values(shift_col, ascending=False).head(20)
                display_cols = ["Gene_name", shift_col, fdr_col, "N_Detections"]
                display_cols = [c for c in display_cols if c in top20.columns]
                print(top20[display_cols].to_string(index=False))
        else:
            print("\n⚠️ 未找到预期的列名，显示前5行：")
            print(df.head())
    else:
        raise FileNotFoundError(f"未找到结果文件: {result_file}")
    return df if os.path.exists(result_file) else None


def main():
    """完整流程：分词 → 状态嵌入 → 扰动 → 统计"""
    print("="*60)
    print(f"🧬 Geneformer 全基因组扰动筛选完整流程 | 扰动模式: {PERTURB_TYPE}")
    print("="*60)
    print(f"⏰ 开始时间: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    
    # 在处理输出目录前检查必要输入
    from pathlib import Path
    if not list(Path(H5AD_PATH).glob("*.h5ad")):
        raise FileNotFoundError(f"输入目录没有 .h5ad 文件：{H5AD_PATH}")
    if not (Path(MODEL_PATH) / "config.json").is_file():
        raise FileNotFoundError(f"模型目录缺少 config.json：{MODEL_PATH}")

    # 准备输出目录
    clean_directories()
    
    print(f"📂 输出目录: {OUT_DIR}")
    
    # Step 1: Tokenize
    dataset_file = step1_tokenize()
    
    # Step 2: 提取状态嵌入
    state_embs_dict = step2_extract_state_embs(dataset_file)
    
    # Step 3: 全基因组扰动
    step3_perturb_all_genes(dataset_file, state_embs_dict)
    
    # Step 4: 统计结果
    step4_stats()
    
    print("\n" + "="*60)
    print(f"✅ {PERTURB_TYPE}模式全基因组扰动筛选完整流程结束！")
    print(f"📁 所有结果保存在: {OUT_DIR}/")
    print(f"⏰ 结束时间: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("="*60)


if __name__ == "__main__":
    main()
