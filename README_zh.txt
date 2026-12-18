C3 固定9递质 4S156 ABS PO/PPO：最新临床总表唯一临床来源

运行：
bash run_all.sh
依赖：已有 r2sn Python 和 po_test R/ordinal 环境，无需再次安装。

临床输入：
/data02/linzhenzong/GB2/Pan-neuro/C3/C3_clinical_cst_7582_20261213_123250_575247/C3_merged_clinical_lesion_add_CST_clinical_cst_recomputed_7582.csv
SDC：
/data02/linzhenzong/GB2/Pan-neuro/C3/C3_SDC_NT/4S156/SDC_mean_matrix_4S156.csv
selected_id 与 subject_id 严格按整数 ID 匹配。负值置零，包含零值的156 ROI等权平均，原表不覆盖。
不使用历史临床表、SAS 或旧 CST 表。所有临床协变量和三个 mRS 结局取自新表；病灶体积 log1p(lesion_volume_ml)。
保留原先 4S156 ABS pooled fixed9 frozen score 7523 人及三图谱影像完整性筛选。对每个时间点从新表全7582人考虑结局，随后限定固定得分队列并完整病例分析，不以旧随访 CSV 作为结局或人员准入。实际样本量可能变化。
原模型历史结果仅用于比较，历史 FDNT CSV 仅用于原有固定影像测量和得分复核。
分类变量保留当前编码，不推断1/2的临床含义。遇到未识别分类编码停止并提示核对字典；数值缺失/越界记录至 QC，不填0。
PO/PPO检验逻辑同原 R 脚本；全局或单变量检验不收敛时报告 unavailable。

输出：results_时间戳/
rebuild_inputs/：匹配审计、合并临床表、负值修正记录
PO_input/clinical_source_QC.csv：变量来源、有效/缺失/非法数值、分类计数
PO_input/clinical_model_input.csv：规范化的最新临床及 mean SDC，含ID，仅本地使用
PO_input/sample_counts_reconstructed.csv：固定得分队列完整病例数
PO_input/archived_vs_updated_model.csv：原结果与更新模型 OR/CI、N、LL
PO_results/：PO_model_reproduction.csv、PO_PC1_primary.csv、PO_predictor_tests.csv、PO_global.csv、PPO_sensitivity.csv
不覆盖原结果。真实服务器文件未在本地访问，已测试合成7582行、负值置零、ID匹配及语法。
建议另做剔除异常SDC被试的敏感性分析。
