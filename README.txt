LipidMS | 甘油磷脂与鞘脂质谱计算器
================================

快速使用
--------
双击 LipidMS.html，用新版 Edge、Chrome、Firefox 或 Safari 打开。这个文件已内嵌所有规则和脚本，可以单独复制，离线运行。无需安装 Python 或连接数据库。

在“分子设置”中选择“甘油磷脂”或“鞘脂”。切换大类时分别保留当前输入。下方“重置”恢复当前大类的默认示例。

mzML 提取与定性
----------------
Windows 解压后双击 Start-LipidMS.cmd。在打开的本地 LipidMS 页面选择“mzML 分析”。其他系统可运行 python mzml_local.py serve。默认地址为 http://127.0.0.1:8765 ，可用 --port 更改。关闭终端即可停止服务。所有输入和运算均留在本机。原有 LipidMS.html 仍可直接用于理论计算。

界面接受 .mzML、.mzML.gz 和按本项目格式生成的 .parquet。目标支持：
  PC 16:0/18:2(9Z,12Z) @ H,Na
  LPC 16:0 @ H
  PE 16:0_18:1 @ H
  +760.5851
  -885.5499

@ 可省略，默认检查该类脂质支持的加合物。单链位次可写 LPC sn2 16:0 @ H，未知时保留两种 EAD 假设。输入裸 m/z 会提取 XIC 和二级谱，脂质定性需要结构化目标。目标链包含双键坐标时才进行这些位置的 EAD 定性，不从全体可能位置中盲猜。合成示例随包提供，包含 PC、LPC 和 PE 三个目标，可验证导入和导出。

命令行
  python mzml_local.py catalog examples/synthetic.mzML
  python mzml_local.py analyze examples/synthetic.mzML --targets examples/targets.json --out result.json --csv features.csv
  python mzml_local.py analyze examples/synthetic.mzML --targets examples/targets.json --out reverse.json --search reverse
  python mzml_local.py analyze examples/synthetic.mzML --targets examples/targets.json --out result.json --cache sample.parquet
  python mzml_local.py cache examples/synthetic.mzML sample.parquet

Python 接口
  from mzml_local import analyze_file
  result = analyze_file("run.mzML", [{"head":"PC","chains":["16:0","18:2(9Z,12Z)"],"adducts":["H","Na"]}],
                        sample_id="sample-01", include_catalog=True)

算法与结果
• mzML 扫描目录优先采用通过校验的文件尾字节偏移，缺失时从 XML 建立偏移。目录阶段不解码峰数组。gzip 首先解包成本机临时文件，便于后续随机读取。支持 32/64 位峰数组和 zlib。MS-Numpress 文件需额外安装 pynumpress 和 numpy。Parquet 缓存需 pyarrow，保存元数据和未降噪的质心峰，避免更改分析参数时继承旧滤波结果。--cache 验证原始文件的 SHA-256 指纹。
• Orbitrap 的 MS1/MS2 容差默认为 10/20 ppm。Q-TOF 与未识别型号采用 20/40 ppm。软件仅在真实的离子阱 CID 分支应用约 0.28 倍前体 m/z 的低质量截止。混合仪器配置优先使用扫描的 ITMS/FTMS 信息。
• XIC 按 ppm 窗二分取峰。多尺度高斯平滑用于寻找局部峰，边界从原始峰形确定，再按梯形法积分。面积单位为强度 × min。M+1、M+2 按理论同位素组成检查，M+0.5017 用于标记多电荷背景。
• 二级谱按 spectrumRef 或最近同极性前置 MS1 关联。DDA 使用前体 m/z 与 RT 范围，宽窗 DIA 使用隔离范围与 RT。纯度采用窗口内目标单同位素强度比例，低于 0.70 标为嵌合。隔离窗缺失时，纯度基于估算的 ±0.5 Da 窗并标明来源。完全共流出的同重组分可能无法通过相关性区分。
• 嵌合谱净化使用碎片色谱与目标 XIC 的 Pearson 相关阈值 0.75，至少需要 4 个不同时间点。证据不足的混合谱保留在未净化共识和峰顶单谱，排除出定性共识。该方法借鉴 MS2Dec 的共流出原理，采用相关性滤波。CID/HCD 用基峰 0.5% 下限，EAD 使用 0.05% 或局部 S/N ≥ 3。谱图熵相似度和加权命中率单独报告。峰顶单谱保留未降噪的质心峰，并提供原始 profile 标志。
• CID/HCD、EAD 分别建立共识，多能量谱中 m/z 取按强度加权均值，强度求和。D̄ 仅使用电子动能相同的可用扫描。其他碎裂方式仍可查看原谱。无 MS2 的目标保留为 MS1_Only。
• 共流出加合物按 RT 差 ≤ 0.03 min 且峰形相关 > 0.85 聚簇。每簇选取一个代表面积，疑似 ISF 单独标示并排除代表定量。PC → LPC 可使用目标库中的母体，或结合可能的酰基增量、母体二级胆碱峰和局部共流出推断。Cer 和 DG 目标自动包含 H-H2O。若手动限定加合物，可写 @ H,H-H2O 保留两者。DG 在此用于母离子和源内脱水参考。伪影判据需要结合结构标准品核实。
• 命名根据已命中的头基、组成、区域异构、双键位置和构型证据递进。结果含 sample_id、raw_rt、aligned_rt、adduct_cluster_id 和 evidence_level。aligned_rt 保留为空，跨文件对齐和面积救援属于未来扩展。逆向流程在给定的候选库中先找二级种子，再回查局部 XIC。输出未校准为实验 FDR，合成数据只用于验证读取、计算及软件行为。

参考
  https://github.com/HUPO-PSI/mzML
  https://www.nature.com/articles/s41467-025-59683-5
  https://doi.org/10.1038/nmeth.3393
  https://pubmed.ncbi.nlm.nih.gov/19040729/
  https://pubmed.ncbi.nlm.nih.gov/33037133/

EAD · 电子活化解离
------------------
选择脂质后打开 EAD 页签，选 [M+H]+ 或 [M+Na]+。EIEIO 理论候选覆盖设定的 10–20 eV 区间。页面可按头基和骨架、远端碳链阶梯、烯丙位三联峰及区域异构体假设筛选。点开质量可核对组成、未舍入 m/z、电子奇偶性及丢失质量。阴阳离子的电子质量仍由电荷决定，电子奇偶按组成与电荷求得。

链字段可写 18:2(9Z,12Z)、18:1(n-9E)、d18:1(4E) 或 24:0(2OH)。d/t 羟基默认分别在 1,3 和 1,3,4，m 的羟基位点需额外结构信息。没有双键位置的链仍计算母离子和适用的骨架诊断候选。碳链阶梯需要已指定的双键位置，末端双键可用 Δ 位点标记。P- 的固有双键计在链内 C1。HexCer 和 LacCer 分别加一、两份己糖净增量，LCB 裂解保留糖部分。

选择或粘贴两列实测峰列表，首列为质荷比，第二列为峰强度。支持 CSV、TSV 和空格分隔文本，可以带 m/z,intensity 标题行。匹配使用 ppm 或 Da 容差内距离最近的峰，等距优先取强度较高的峰。D̄ 用甲基侧烯丙位独立匹配的失氢与自由基信号，遵循配置要求的 6–16 eV 能量范围。D̄ > 0.05 标为 E，D̄ < −0.10 标为 Z，两个阈值本身和中间区间为未定。峰强和电子能量会影响结果，请用实测标准品校准。图中金色峰标记有实测匹配的理论碎片。导出 EAD CSV 采用当前筛选范围，EAD JSON 存完整理论候选与匹配结果。

Python 示例
  python lipid_ms.py PC 16:0 "18:2(9Z,12Z)" --ead --precursor H
  python lipid_ms.py LPC 18:0 --ead --sn-position 2
  python lipid_ms.py HexCer "d18:1(4E)" 16:0 --ead --precursor Na
  python lipid_ms.py PC 16:0 "18:2(9Z,12Z)" --ead --precursor Na --spectrum peaks.csv --energy 10

原说明的数值和规则校核
• PS 丢失 87.0320 Da 使用丝氨酸残基 C3H5NO2。游离丝氨酸 C3H7NO3 质量为 105.0426 Da。
• PC 16:0/18:2 的计算值为 489.3214。甘油磷脂两链顺序未知时分别计算两个区域异构体，避免将候选片段当作已确定位点。
• Lyso 按已占据的链位点命名。sn-2 占链、C1 空闲时计算 CH3O· 丢失 31.0184 Da。sn-1 占链时计算酯链丢失。
• Cer t18:1/24:0 的 [M+Na]+ 是 688.6214。附给的 690.6371 对应 t18:0/24:0。Cer d18:1/24:0(2OH) 与 t18:1/24:0 同分子式。t18:1 的 280.236、322.248、389.363 按原说明保留为参考 m/z，组成待确认。
• 固定诊断峰与断链阶梯是理论候选。PC 与 SM 的头基诊断簇和双键相邻峰有实验文献依据，金属头基簇、α-羟基及其他组合通道请以对应标准品核实。
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5928438/
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4847632/
  https://doi.org/10.1021/acs.analchem.6b04734

按母离子查看 MS²
----------------
在“MS² 碎片”页选择母离子，峰位图、路径说明和明细会同步更新。点开一行可看到本步的实际起点和未舍入质量。选择“导出结果 → 当前母离子 · CSV”只导出当前分支。完整 CSV 中类别“按母离子 MS²”的“路径”列为选定的母离子，“起始离子”列为本步的实际起点。原有各个汇总页签同时保留。JSON 中 ms2_by_precursor 按母离子编号列出各步结果。未配置的分支返回空列表，不代表实验上不会出现其他碎片。

• 每类脂质均计算 H、Na、K、NH4、Li、-H、HCOO、CH3COO、Cl 九种离子形式。PC、LPC 和 SM 还计算 -CH3。锂和氯采用 ⁷Li 7.01600344 Da 和 ³⁵Cl 34.96885268 Da。所有加合离子均按电荷计算一次电子质量修正。
• 质子和铵加合分支包含酯链的 [RCO]⁺ 或鞘脂 N-酰基的质子化酰胺、乙烯基酰胺。以铵加合物出发时，部分路径先脱去 NH₃。鞘二烯醇 d18:2 的质子化、脱水和双脱水产物为 298.2741、280.2635、262.2529。
• 金属头基按中性磷酸头基加 Li、Na 或 K 计算。头基金属盐按同一头基去 H 后加金属得到中性组成，再与脂肪酸或烯酮一同扣除，避免把裸金属阳离子当成中性丢失。SM 加钠时列出磷酸胆碱与甲醛联合丢失，Cer 无磷酸头基，仅列甲醛丢失。
• PC、LPC、SM 的甲酸根、乙酸根和氯离子加合物分别先丢失 60.0211、74.0368、49.9923 Da。若选择 [M−CH₃]⁻，则直接开始后续碎裂。C₃H₁₀N 和 C₅H₁₂N 的组合丢失按所列起点计算，SM 的 FA 组合项按对应游离酸的元素组成扣除，不作为游离羧酸根单独报告。罕见的 [M−H]⁻ 不强行转为去甲基离子。PI、PG 分别列出甘油磷酸肌醇和双甘油磷酸的逐级脱水产物。
• 所有结果均为理论候选。醚链断裂、胆碱联合丢失和头基金属盐组合等按指定规则与下述假设计量，未用实测谱库校准，不提供强度排序。规则划分参考 Greazy 的金属和非金属加合分支，不是对该软件的完整复现。
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4996967/
  https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=Li
  https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=Cl

鞘脂
----
1. 切到“鞘脂”，选择 SPH（游离长链碱基）、Cer（神经酰胺）或 SM（鞘磷脂）。
2. 长链碱基按 m、d、t 加碳数和双键数输入，三个前缀分别表示一、二、三个羟基。可输入 m18:1、d18:1、d18:0、t18:0 等，碳数至少为 3。SPH 自动停用第二条链。Cer 和 SM 的第二条链为 N-连接酰基，支持 16:0、24:1 等普通链，以及 h16:0 和 16:0(2OH) 两种等价的 α-羟基写法。
3. “长链碱基”显示质子化碱基和脱水系列。单羟基碱基仅列出一次脱水，避免出现负氧原子数。二羟基及以上列出两次脱水以及脱水并丢失甲醛，三羟基另列三次脱水。C₁ 羟甲基丢失及 SM 头基连接假定有 C₁ 羟基，仅凭羟基数无法确定位置。1-脱氧碱基不适用常规 SM 结构。
4. “N-酰基”显示 S、T、U 理论阴离子和中性丢失产物。序列字母沿用本项目输入规则，跨文献比对时请核实分子式。Cer 以 [M−H]⁻ 为起点，另列两种丢失后再脱水的产物。SM 的甲酸根、乙酸根或氯离子加合物先形成 [M−CH₃]⁻。本模型仅为 α-羟基 Cer 额外列出弱羧酸根候选。SM 的酰基和碱基碎片可能需要较高碰撞能量。
5. “母离子”包含 9 种通用离子形式以及 SM 的去甲基离子。SPH 与 Cer 另外显示 [M+H−H₂O]⁺ 源内脱水，质量偏移量相对于中性分子。SM 有独立的“头基碎片”页签，不沿用 PC 的甘油骨架碎片。鞘脂峰图按当前页签缩放。不同路径可以产生相同 m/z，详情与导出保留各条记录。
6. 以上均为候选离子的组成计算，不保证在给定能量下能够检出。

鞘脂输入与结果示例
------------------
  python lipid_ms.py SPH t18:0
  python lipid_ms.py Cer d18:1 16:0
  python lipid_ms.py SM d18:1 16:0
  python lipid_ms.py Cer d18:0 h16:0

  from lipid_ms import calculate
  result = calculate("SM", ["d18:1", "16:0"])
  print(result["formula"], result["precursors"]["H"]["mz"])
  for row in result["acyl_fragments"]:
      print(row["name"], row["formula"], row["mz"], row["loss_mass"])

鞘脂结果含 family="SP"、lcb、n_acyl、precursors、source_ions、routes、lcb_fragments、acyl_fragments、head_fragments 和 ionization_note。鞘脂仅有一条或没有 N-酰基，所以 acyl_fragments 直接按碎片逐项排列。SPH 的 n_acyl 为空，routes 和 acyl_fragments 为列表且长度为零。GP 接口保持原结构。

鞘脂精确质量校核
----------------
• Cer d18:1/16:0 中性式 C34H67NO3，537.5121 Da。甲酸根加合物为 582.5103，原表 582.5030 与给定原子质量不符。去质子化母离子 536.5048。N-酰基丢失后 298.2752 和 281.2486，再脱水后 280.2646 和 263.2380。
  https://www.rsc.org/suppdata/c8/an/c8an01219a/c8an01219a1.pdf#page=7
• SM 的净增量为 C5H12NO3P。SM d18:1/16:0 中性分子式 C39H79N2O6P，702.5676 Da。C39H80N2O6P⁺ 为质子化后的离子组成。SM 和 PC 的 [M+H]⁺ 标称质量分别为奇数和偶数。标称质量按各同位素质量数相加，不使用精确质量四舍五入。
  https://lipidmaps.org/databases/lmsd/LMSP03010003?LMID=LMSP03010003
• SM d18:1/16:0 的 [M+H]⁺ 是 703.5749，[M+Na]⁺ 是 725.5568。负模式甲酸根和乙酸根加合物为 747.5658 和 761.5814。去甲基化有效母离子为 687.5446，丢失烯酮和脂肪酰胺分别得到 449.3150 和 432.2884。去甲基化磷酸胆碱按 C4H11NO4P⁻ 计算为 168.0431，沿用已校正的 PC 规则。
  https://lipidomicstandards.org/lipid-class-specific-fragments/

甘油磷脂
--------
1. 选择双酰基 GP 或单酰基 Lyso，再选头基。支持 PC、PE、PA、PG、PI、PS 及对应溶血形式。
2. 直接输入 16:0 等碳数和双键数，或从箭头菜单选择。仅当位次已知时才勾选 sn-1 / sn-2。下划线表示未知位次，斜线表示已知顺序。第一条链支持酯键、O- 烷基醚、P- 烯基醚。两条链时选择醚键自动按 sn-1 / sn-2 排列。P-18:0 中的 0 不含固有乙烯基双键。sn-2 只接受酯链。Lyso 单醚链没有酯链，所以不生成酯链丢失。
   O- 净增量为 C(n)H(2n−2d)，P- 为 C(n)H(2n−2d−2)。R₁⁺ 按烷基正离子计。P- 联合丢失中的脂肪醇和头基醇分别由两种净增量加一分子水得到。PA 无额外头基醇，只扣除链醇。
3. “酰基碎片”页汇总负离子模式的酯链碎片。展开“有效母离子”查看起点，单击各行检查离子式及未舍入数值。“母离子”和“头基碎片”页分别展示 MS¹ 和按正负模式汇总的头基产物。
4. 甘油磷脂在汇总页的峰图只标出负离子酰基碎片、负离子头基碎片与有效母离子。线高不代表丰度。窄屏可能省略密集标签，可查看峰的提示和表格。重合峰在图中共用位置，表格和导出仍按链、归属和路径保留各条记录。
5. “导出结果”保存完整 CSV 或 JSON。“复制表格”复制当前页签的制表符分隔数据。如果用电子表格导入 CSV，建议将“酰基链”列设为文本，以免 16:0 被自动转为时间。

计算规则
--------
按附件的单同位素质量与电子质量 0.00054858 Da 计算，限单电荷。浏览器用 10⁻⁸ Da 定点整数，Python 用 Decimal。运算全程保留八位，最终以四舍五入显示四位小数。按给定精度准确计算理论质量，不包含仪器误差、同位素包络或相对峰强预测。

每条酰基的游离脂肪酸为 C(C) H(2C−2D) O₂。羧酸根少一个 H 并加一个电子。烯酮由脂肪酸减去 H₂O 得到，同时也是拼装分子时的酰基净增量。C ≥ 20 且 D ≥ 4 时另列羧酸根失去 CO₂ 的理论产物。

PA、PE、PG、PI 的中性丢失从 [M−H]⁻ 开始。PC 从 [M−CH₃]⁻ 开始，甲酸根和乙酸根的加合物分别先失去甲酸甲酯和乙酸甲酯。PS 先失去丝氨酸残基 C₃H₅NO₂，另列从 [M−H]⁻ 开始的直接路径。溶血形式使用相同规则，烯酮丢失标为理论参考。PS 两种路径共用同一条链的羧酸根，不重复计数。

核对示例
--------
PC 16:0_18:1 的中性分子式为 C42H82NO8P，单同位素质量 759.5778 Da。
甲酸根加合物 804.5760 和乙酸根加合物 818.5917 均得到有效母离子 744.5549。
酰基     羧酸根 m/z    烯酮丢失产物 m/z    游离脂肪酸丢失产物 m/z
16:0     255.2330      506.3252             488.3146
18:1     281.2486      480.3096             462.2990

16:0 丢失脂肪酸的计算为 744.55487891 − 256.24023020 = 488.31464871。直接使用显示的四位小数相减会产生末位误差。
LPE 18:1 从 478.2939 丢失脂肪酸得到 196.0380，与脱水甘油磷酸乙醇胺重合。20:4 和 22:6 的脱羧产物分别为 259.2431 和 283.2431。

Python 接口与测试
-----------------
在解压目录中运行，Python 3.9 及以上仅需标准库。保留 lipid_ms.py 和 rules.json 在同一目录。
  python lipid_ms.py PC 16:0 18:1
  python lipid_ms.py PC 16:0 18:1 --precursor "[M-CH3]-"
  python lipid_ms.py PE P-18:0 20:4 --precursor Na
  python lipid_ms.py PC 16:0 18:1 --bond ether --precursor Li
  python lipid_ms.py LPE 18:1
  python lipid_ms.py PS 18:0 20:4 --ordered

导入示例
  from lipid_ms import calculate
  result = calculate("PS", [(16, 0), (18, 1)], ordered=True)
  for chain in result["acyl_fragments"]:
      print(chain["acyl_label"], chain["rcoo_mz"], chain["nl_fa_mz"], chain["nl_ketene_mz"])
      for loss in chain["losses"]:
          print(loss["route"], loss["nl_fa_mz"], loss["nl_ketene_mz"])

可用 calculate("PE", ["P-18:0", "20:4"], precursor="Na")，或 calculate("PE", ["18:0","20:4"], bond="vinyl-ether")。bond 可为 acyl、ether 或 vinyl-ether。precursor 接受编号或完整离子式，只筛选 ms2_by_precursor，不删除跨加合物的汇总字段。命令行使用负号开头的编号时可写 --precursor=-CH3。
每个 MS² 结果中的 precursor 为所选加合物编号。start_label、start_mz 是实际起点。loss_formula、loss_mass 只表示本步中性丢失。固定或直接生成的碎片不虚构丢失质量。ether 保存首链的标签、净增量和醇式，GP 的 acyl_fragments 只含真正的酯链。

precursors 是按加合物编号索引的字典。routes 包含起点和前置丢失 via。acyl_fragments 是按输入顺序保留的列表，nl_fa_mz 与 nl_ketene_mz 为主路径的产物 m/z，losses 列出全部路径。fa_mass 和 ketene_mass 是中性质量，单位为 Da。co2_loss_mz 仅在符合阈值时有值。head_fragments 包括固定头基离子及动态丢失产物。质量均为字符串以保留尾零，exact_ 前缀字段提供八位值。无效输入抛出 ValueError。

单元测试    python -B -m unittest -v
两端比对    python -B verify_parity.py    （可选，需要 Node.js 18 或更高版本）
重建单文件  python -B build.py
规则源为 rules.json。修改规则后请重建 LipidMS.html。engine.js 为定点计算引擎，app.js、style.css、template.html 为界面代码。

校核与参考
----------
甘油磷脂附件里两组分子式和目标质量不一致，程序按离子组成校正。
• PC 去甲基化磷酸胆碱为 [C4H11NO4P]⁻，168.0431。附件原式 [C5H13NO4P]⁻ 的理论值为 182.0588。
  https://doi.org/10.37349/eff.2023.00008
• PI 的 [C9H14O9P]⁻、[C9H16O10P]⁻ 和 [C9H18O11P]⁻ 分别为 297.0381、315.0487 和 333.0592，对应甘油磷酸肌醇脱两分子水、脱一分子水和未脱水。
  https://www.lipidmaps.org/tools/structuredrawing/GP_p.php?headgroup=PI&sn1=14%3A0&sn2=0%3A0
• sn 位次丰度提示仅为经验趋势，碰撞能量、仪器类型和链组成都可能影响强弱，不能仅凭峰强确定位次。PA 和 PI 尤其需要区分丢失通道与羧酸根通道。
  https://pubmed.ncbi.nlm.nih.gov/9773525/
  https://pubmed.ncbi.nlm.nih.gov/10976887/
  https://pmc.ncbi.nlm.nih.gov/articles/PMC2723218/
