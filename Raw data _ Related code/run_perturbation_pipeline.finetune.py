"""
脚本：run_perturbation_pipeline.py
功能：全基因组扰动筛选完整流程（含微调）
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
TOKEN_OUT_DIR = "perturb.tokenized_data"     # 分词输出目录
TOKEN_PREFIX = "disease_cells"               # 分词输出前缀

# ----- Step 2: 微调参数 -----
ENABLE_FINETUNE = True                       # True=启用微调，False=跳过微调直接使用预训练模型
FINETUNE_OUT_DIR = "perturb.fin_model"       # 微调模型输出目录
NUM_CLASSES = 2                              # 分类数（Control/Disease = 2）
FINETUNE_EPOCHS = 10                         # 训练轮数
FINETUNE_LR = 1.5e-5                         # 学习率
FINETUNE_BATCH_SIZE = 5                      # 批次大小（8GB显存推荐4-8）
FINETUNE_HYPEROPT_TRIALS = 0                 # 超参数搜索次数（0=跳过搜索，避免Ray依赖）
ATTR_TO_SPLIT = None                         # None=不按样品分组，按细胞自动划分
ATTR_TO_BALANCE = ["Type"]                   # 平衡的属性列表

# ----- Step 3-5: 通用参数 -----
MODEL_PATH = "Geneformer-V1-10M"             # 预训练模型路径（微调时作为起点）
OUT_DIR = "perturb.Result"                   # 所有结果输出目录
PERTURB_PREFIX = f"all_genes_{PERTURB_TYPE}_perturb"
STATS_PREFIX = f"all_genes_{PERTURB_TYPE}_stats"

# ----- 性能参数（8GB显存优化）-----
MAX_NCELLS = 1000                            # 分析细胞数（显存不足减小到500或200）
FORWARD_BATCH_SIZE = 100                     # 前向传播批次大小（显存不足减小到2或1）

# ----- 是否清空旧结果 -----
CLEAN_START = True                           # True=清空旧结果重新运行，False=续跑

# ============================================================
# 以下代码无需修改
# ============================================================

os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore")

from geneformer import TranscriptomeTokenizer, InSilicoPerturber, EmbExtractor, InSilicoPerturberStats
from geneformer import Classifier


# ============================================================
# 辅助函数
# ============================================================

def clear_gpu_memory():
    """清理GPU显存"""
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        print("   🧹 GPU显存已清理")


def clean_directories():
    """清空旧的输出目录，确保从头运行"""
    if not CLEAN_START:
        print("ℹ️ CLEAN_START=False，保留已有结果，跳过已完成步骤")
        return
    
    print("\n" + "="*60)
    print("🧹 清空旧结果（CLEAN_START=True）")
    print("="*60)
    
    dirs_to_clean = [TOKEN_OUT_DIR, OUT_DIR]
    if ENABLE_FINETUNE:
        dirs_to_clean.append(FINETUNE_OUT_DIR)
    
    for dir_path in dirs_to_clean:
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


def is_finetuned_model(model_path):
    """判断给定的模型路径是否为微调后的模型"""
    if not ENABLE_FINETUNE:
        return False
    
    finetune_indicators = ["CellClassifier", "ksplit", "finetuned"]
    return any(indicator in model_path for indicator in finetune_indicators)


def find_finetuned_model(finetune_dir):
    """在微调输出目录中查找最佳的微调模型路径"""
    if not os.path.exists(finetune_dir):
        return None
    
    print(f"   🔍 在 {finetune_dir} 中查找微调模型...")
    
    # ✅ 遍历所有子目录
    for item in os.listdir(finetune_dir):
        item_path = os.path.join(finetune_dir, item)
        if os.path.isdir(item_path):
            # 检查是否有 ksplit1 子目录
            ksplit_path = os.path.join(item_path, "ksplit1")
            if os.path.exists(ksplit_path):
                # 支持 .bin 和 .safetensors 两种格式
                if os.path.exists(os.path.join(ksplit_path, "pytorch_model.bin")) or \
                   os.path.exists(os.path.join(ksplit_path, "model.safetensors")):
                    print(f"   ✅ 找到微调模型 (ksplit1): {ksplit_path}")
                    return ksplit_path
            # 检查当前目录是否直接包含模型文件
            elif os.path.exists(os.path.join(item_path, "pytorch_model.bin")) or \
                 os.path.exists(os.path.join(item_path, "model.safetensors")):
                print(f"   ✅ 找到微调模型: {item_path}")
                return item_path
    
    # 如果没有找到，再深层遍历一次
    for root, dirs, files in os.walk(finetune_dir):
        if "config.json" in files:
            if "pytorch_model.bin" in files or "model.safetensors" in files:
                print(f"   ✅ 找到微调模型: {root}")
                return root
    
    print(f"   ⚠️ 未找到微调模型")
    return None


def check_model_valid(model_path):
    """校验模型是否有效"""
    if not model_path:
        return False
    if not os.path.exists(model_path):
        return False
    if not os.path.exists(os.path.join(model_path, "config.json")):
        return False
    # ✅ 支持 .bin 和 .safetensors 两种格式
    has_model = any(f.endswith('.bin') or f.endswith('.safetensors') or f.endswith('.pt') or f.endswith('.pth') 
                   for f in os.listdir(model_path))
    if not has_model:
        return False
    return True


# ============================================================
# 主要步骤函数
# ============================================================

def step1_tokenize():
    """Step 1: 将h5ad文件转换为Geneformer的dataset格式"""
    print("\n" + "="*60)
    print("📍 Step 1/5: Tokenize (h5ad → dataset)")
    print("="*60)
    
    dataset_file = os.path.join(TOKEN_OUT_DIR, f"{TOKEN_PREFIX}.dataset")
    
    if not CLEAN_START and os.path.exists(dataset_file):
        try:
            with open(dataset_file, 'rb') as f:
                header = f.read(10)
                if header:
                    print(f"   ✅ 数据集已存在且有效: {dataset_file}")
                    return dataset_file
        except:
            print(f"   ⚠️ 数据集文件损坏，重新生成...")
    
    print(f"   输入目录: {H5AD_PATH}")
    print(f"   输出目录: {TOKEN_OUT_DIR}")
    print(f"   文件前缀: {TOKEN_PREFIX}")
    
    # ✅ 只保留 Type 列（不按样品分组，不需要 orig.ident）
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
    
    clear_gpu_memory()
    
    print(f"✅ 分词完成，序列自动限制2048")
    print(f"   Type列已保留（Control/Disease）")
    return dataset_file


def step2_finetune(dataset_file):
    """
    Step 2: 微调模型
    将预训练模型在你的数据上微调，使其更擅长区分 Control vs Disease
    """
    if not ENABLE_FINETUNE:
        print("\n" + "="*60)
        print("⏭️ Step 2/5: 微调已跳过 (ENABLE_FINETUNE=False)")
        print("="*60)
        print("   将直接使用预训练模型进行后续分析")
        return MODEL_PATH
    
    print("\n" + "="*60)
    print("📍 Step 2/5: 微调模型 (Fine-tuning)")
    print("="*60)
    
    if not CLEAN_START:
        existing_model = find_finetuned_model(FINETUNE_OUT_DIR)
        if existing_model and check_model_valid(existing_model):
            print(f"   ✅ 已存在有效的微调模型: {existing_model}")
            print(f"   💡 如需重新微调，请设置 CLEAN_START=True")
            return existing_model
        elif existing_model:
            print(f"   ⚠️ 找到模型目录但文件不完整，重新微调...")
    
    print(f"   输入数据: {dataset_file}")
    print(f"   输出目录: {FINETUNE_OUT_DIR}")
    print(f"   分类数: {NUM_CLASSES}")
    print(f"   训练轮数: {FINETUNE_EPOCHS}")
    print(f"   学习率: {FINETUNE_LR}")
    print(f"   批次大小: {FINETUNE_BATCH_SIZE} (8GB显存推荐4-8)")
    print(f"   按患者划分: {ATTR_TO_SPLIT}")
    print(f"   超参数搜索: {FINETUNE_HYPEROPT_TRIALS} 次")
    print(f"   开始时间: {datetime.datetime.now().strftime('%H:%M:%S')}")
    
    try:
        # 定义 cell_state_dict（二分类必需）
        cell_state_dict = {
            "state_key": "Type",
            "states": ["Control", "Disease"]
        }
        
        # 训练参数
        training_args = {
            "num_train_epochs": FINETUNE_EPOCHS,
            "learning_rate": FINETUNE_LR,
            "lr_scheduler_type": "cosine_with_restarts",
            "warmup_steps": 500,
            "weight_decay": 0.1,
            "per_device_train_batch_size": FINETUNE_BATCH_SIZE,
            "seed": 42,
        }
        
        # 初始化分类器
        cc = Classifier(
            classifier="cell",
            cell_state_dict=cell_state_dict,
            training_args=training_args,
            max_ncells=MAX_NCELLS,
            freeze_layers=0,
            forward_batch_size=FORWARD_BATCH_SIZE * 4,
            nproc=1,
            model_version="V1"
        )
        
        # 准备数据（不按样品分组，按细胞自动划分）
        print(f"\n   → 准备训练/验证数据集...")
        cc.prepare_data(
            input_data_file=dataset_file,
            output_directory=FINETUNE_OUT_DIR,
            output_prefix="finetuned",
            attr_to_split=ATTR_TO_SPLIT,
            attr_to_balance=ATTR_TO_BALANCE
        )
        
        train_dataset = os.path.join(FINETUNE_OUT_DIR, "finetuned_labeled_train.dataset")
        id_dict_file = os.path.join(FINETUNE_OUT_DIR, "finetuned_id_class_dict.pkl")
        
        if not os.path.exists(train_dataset) or not os.path.exists(id_dict_file):
            raise FileNotFoundError("数据准备失败，请检查 Type 列是否存在")
        
        # 训练
        print(f"\n   → 开始训练...")
        all_metrics = cc.validate(
            model_directory=MODEL_PATH,
            prepared_input_data_file=train_dataset,
            id_class_dict_file=id_dict_file,
            output_directory=FINETUNE_OUT_DIR,
            output_prefix="finetuned",
            attr_to_split=ATTR_TO_SPLIT,
            attr_to_balance=ATTR_TO_BALANCE,
            n_hyperopt_trials=FINETUNE_HYPEROPT_TRIALS
        )
        
        clear_gpu_memory()
        
        finetuned_model = find_finetuned_model(FINETUNE_OUT_DIR)
        
        if finetuned_model and check_model_valid(finetuned_model):
            print(f"\n   ✅ 微调完成！最佳模型: {finetuned_model}")
            print(f"   ⏰ 结束时间: {datetime.datetime.now().strftime('%H:%M:%S')}")
            
            if all_metrics:
                print(f"\n   📊 训练指标:")
                for key, value in all_metrics.items():
                    if isinstance(value, (int, float)):
                        print(f"      {key}: {value:.4f}")
            
            return finetuned_model
        else:
            print(f"\n   ⚠️ 微调完成但未找到有效模型，使用预训练模型")
            return MODEL_PATH
            
    except Exception as e:
        print(f"\n   ❌ 微调失败: {e}")
        print(f"   ⚠️ 将使用预训练模型继续分析")
        import traceback
        traceback.print_exc()
        clear_gpu_memory()
        return MODEL_PATH


def step3_extract_state_embs(dataset_file, model_path):
    """Step 3: 提取Control和Disease状态的均值嵌入"""
    print("\n" + "="*60)
    print("📍 Step 3/5: 提取状态嵌入 (Control / Disease)")
    print("="*60)
    
    is_finetuned = is_finetuned_model(model_path)
    model_type = "CellClassifier" if is_finetuned else "Pretrained"
    
    if is_finetuned:
        emb_layer = 0
        print(f"   💡 微调模型使用 emb_layer=0 (分类层特征)")
    else:
        emb_layer = -1
        print(f"   💡 预训练模型使用 emb_layer=-1 (倒数第二层通用嵌入)")
    
    print(f"   使用模型: {model_path}")
    print(f"   模型类型: {model_type}")
    print(f"   emb_layer: {emb_layer}")
    
    state_emb_file = os.path.join(OUT_DIR, "state_embs_dict.pkl")
    
    if not CLEAN_START and os.path.exists(state_emb_file):
        try:
            with open(state_emb_file, "rb") as f:
                state_dict = pickle.load(f)
                if "Control" in state_dict and "Disease" in state_dict:
                    print(f"   ✅ 状态嵌入已存在且有效: {state_emb_file}")
                    return state_dict
        except:
            print(f"   ⚠️ 状态嵌入文件损坏，重新提取...")
    
    embex = EmbExtractor(
        model_type=model_type,
        num_classes=NUM_CLASSES if is_finetuned else 0,
        emb_mode="cell",
        cell_emb_style="mean_pool",
        emb_layer=emb_layer,
        forward_batch_size=100,
        nproc=1,
        model_version="V1",
        summary_stat="exact_mean"
    )
    
    print("   → 提取 Control 状态...")
    control_emb = embex.extract_embs(
        model_directory=model_path,
        input_data_file=dataset_file,
        output_directory=OUT_DIR,
        output_prefix="control_state",
        cell_state={"Type": "Control"}
    )
    
    print("   → 提取 Disease 状态...")
    disease_emb = embex.extract_embs(
        model_directory=model_path,
        input_data_file=dataset_file,
        output_directory=OUT_DIR,
        output_prefix="disease_state",
        cell_state={"Type": "Disease"}
    )
    
    clear_gpu_memory()
    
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


def step4_perturb_all_genes(dataset_file, state_embs_dict, model_path):
    """Step 4: 执行全基因组虚拟敲除/过表达扰动"""
    print("\n" + "="*60)
    print(f"📍 Step 4/5: 全基因组扰动 (perturb_type = {PERTURB_TYPE})")
    print("="*60)
    
    is_finetuned = is_finetuned_model(model_path)
    model_type = "CellClassifier" if is_finetuned else "Pretrained"
    
    if is_finetuned:
        emb_layer = 0
        print(f"   💡 微调模型使用 emb_layer=0 (分类层特征)")
    else:
        emb_layer = -1
        print(f"   💡 预训练模型使用 emb_layer=-1 (倒数第二层通用嵌入)")
    
    print(f"   使用模型: {model_path}")
    print(f"   模型类型: {model_type}")
    print(f"   emb_layer: {emb_layer}")
    print(f"   扰动模式说明: {'敲除(删除基因token)' if PERTURB_TYPE == 'delete' else '过表达(基因移至序列头部)'}")
    print(f"   分析 {MAX_NCELLS} 个细胞 × 所有基因")
    print(f"   显存优化: forward_batch_size={FORWARD_BATCH_SIZE}")
    print(f"   开始时间: {datetime.datetime.now().strftime('%H:%M:%S')}")
    
    perturb_file = os.path.join(OUT_DIR, f"{PERTURB_PREFIX}.h5ad")
    if not CLEAN_START and os.path.exists(perturb_file):
        try:
            import h5py
            with h5py.File(perturb_file, 'r') as f:
                if len(f.keys()) > 0:
                    print(f"   ✅ 扰动结果已存在且有效: {perturb_file}")
                    return
        except:
            print(f"   ⚠️ 扰动结果文件损坏，重新生成...")
    
    isp = InSilicoPerturber(
        perturb_type=PERTURB_TYPE,
        genes_to_perturb="all",
        model_type=model_type,
        num_classes=NUM_CLASSES if is_finetuned else 0,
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
        emb_layer=emb_layer,
        forward_batch_size=FORWARD_BATCH_SIZE,
        nproc=1,
        model_version="V1",
        clear_mem_ncells=100
    )
    
    isp.perturb_data(
        model_path,
        dataset_file,
        OUT_DIR,
        PERTURB_PREFIX
    )
    
    clear_gpu_memory()
    
    print(f"   ✅ {PERTURB_TYPE}扰动完成! 结束时间: {datetime.datetime.now().strftime('%H:%M:%S')}")


def step5_stats():
    """Step 5: 统计扰动结果，生成候选基因排名"""
    print("\n" + "="*60)
    print(f"📍 Step 5/5: 统计结果 (perturb_type = {PERTURB_TYPE})")
    print("="*60)
    
    state_emb_file = os.path.join(OUT_DIR, "state_embs_dict.pkl")
    with open(state_emb_file, "rb") as f:
        state_embs_dict = pickle.load(f)
    
    stats = InSilicoPerturberStats(
        mode="goal_state_shift",
        genes_perturbed="all",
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
    
    clear_gpu_memory()
    
    result_file = os.path.join(OUT_DIR, f"{STATS_PREFIX}.csv")
    if os.path.exists(result_file):
        df = pd.read_csv(result_file)
        
        # ========================== 修改处 START ==========================
        # 删除 Gene_name 为空的行（包括 NaN 和空字符串），并覆盖原文件（静默过滤）
        if 'Gene_name' in df.columns:
            df = df.dropna(subset=['Gene_name'])
            df = df[df['Gene_name'].astype(str).str.strip() != '']
            df.to_csv(result_file, index=False)  # 覆盖原文件，使后续候选基因也基于过滤后数据
        # ========================== 修改处 END ==========================
        
        print("\n" + "="*70)
        print(f"📊 全基因组{PERTURB_TYPE}扰动筛选结果")
        print(f"   总基因数: {len(df)}")
        print("="*70)
        
        print(f"\n📋 可用列名: {df.columns.tolist()}")
        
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
            sig_df = df[df[fdr_col] < 0.05].copy()
            print(f"\n🎯 显著基因数 (FDR<0.05): {len(sig_df)}")
            
            if len(sig_df) > 0:
                sig_df = sig_df.sort_values(shift_col, ascending=False)
                print("\n🏆 Top 20 候选基因（扰动后最能逆转疾病）：")
                display_cols = ["Gene_name", shift_col, fdr_col, "N_Detections"]
                display_cols = [c for c in display_cols if c in sig_df.columns]
                print(sig_df[display_cols].head(20).to_string(index=False))
                
                sig_df.to_csv(os.path.join(OUT_DIR, f"candidate_target_genes_{PERTURB_TYPE}.csv"), index=False)
                print(f"\n💾 候选基因已保存: {OUT_DIR}/candidate_target_genes_{PERTURB_TYPE}.csv")
            else:
                print("\n⚠️ 没有FDR<0.05的基因")
                print("   建议: 1. 增大 max_ncells  2. 增加微调轮数")
                print("\n📊 显示Top 20（按位移排序）：")
                top20 = df.sort_values(shift_col, ascending=False).head(20)
                display_cols = ["Gene_name", shift_col, fdr_col, "N_Detections"]
                display_cols = [c for c in display_cols if c in top20.columns]
                print(top20[display_cols].to_string(index=False))
        else:
            print("\n⚠️ 未找到预期的列名，显示前5行：")
            print(df.head())
        
        return df
    else:
        print(f"❌ 未找到结果文件: {result_file}")
        return None


# ============================================================
# 主函数
# ============================================================

def main():
    """完整流程：分词 → 微调 → 状态嵌入 → 扰动 → 统计"""
    print("="*60)
    print(f"🧬 Geneformer 全基因组扰动筛选完整流程 | 扰动模式: {PERTURB_TYPE}")
    print(f"   微调: {'启用 ✅' if ENABLE_FINETUNE else '跳过 ❌'}")
    print(f"   GPU显存: {torch.cuda.get_device_properties(0).total_memory / 1024**3:.1f} GB" if torch.cuda.is_available() else "   GPU: 未检测到")
    print("="*60)
    print(f"⏰ 开始时间: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    
    clean_directories()
    
    print(f"📂 输出目录: {OUT_DIR}")
    if ENABLE_FINETUNE:
        print(f"📂 微调输出目录: {FINETUNE_OUT_DIR}")
    
    try:
        dataset_file = step1_tokenize()
        
        model_path = step2_finetune(dataset_file)
        
        if not check_model_valid(model_path):
            print(f"⚠️ 警告: 模型路径 {model_path} 无效，使用预训练模型")
            model_path = MODEL_PATH
        
        state_embs_dict = step3_extract_state_embs(dataset_file, model_path)
        
        step4_perturb_all_genes(dataset_file, state_embs_dict, model_path)
        
        step5_stats()
        
        clear_gpu_memory()
        
        print("\n" + "="*60)
        print(f"✅ {PERTURB_TYPE}模式全基因组扰动筛选完整流程结束！")
        print(f"📁 所有结果保存在: {OUT_DIR}/")
        if ENABLE_FINETUNE:
            print(f"📁 微调模型保存在: {FINETUNE_OUT_DIR}/")
        print(f"⏰ 结束时间: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        print("="*60)
        
    except KeyboardInterrupt:
        print("\n\n⚠️ 用户中断执行")
        print("💡 提示: 设置 CLEAN_START=False 可从中断处继续")
        clear_gpu_memory()
    except Exception as e:
        print(f"\n\n❌ 执行过程中出现错误: {e}")
        print("💡 提示: 设置 CLEAN_START=False 可从中断处继续")
        import traceback
        traceback.print_exc()
        clear_gpu_memory()


if __name__ == "__main__":
    main()
