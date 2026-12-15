Easylipid | 甘油磷脂与鞘脂质谱计算器
================================

快速使用
--------
双击 Easylipid.html，用新版 Edge、Chrome、Firefox 或 Safari 打开。这个文件已内嵌所有规则和脚本，可以单独复制，离线运行。无需安装 Python 或连接数据库。

在“分子设置”中选择“甘油磷脂”或“鞘脂”。切换大类时分别保留当前输入。下方“重置”恢复当前大类的默认示例。

mzML 提取与定量
----------------
Windows 解压后双击 Start-Easylipid.cmd。在打开的本地 Easylipid 页面选择“mzML 分析”。其他系统可运行 python mzml_local.py serve。默认地址为 http://127.0.0.1:8765 ，可用 --port 更改。关闭终端即可停止服务。所有输入和运算均留在本机。Easylipid.html 可直接用于理论计算。

界面接受 .mzML、.mzML.gz 和按本项目格式生成的 .parquet。目标支持：
  PC 16:0/18:2(9Z,12Z) @ H,Na
  LPC 16:0 @ H
  PE 16:0_18:1 @ H
  +760.5851
  -885.5499

@ 可省略，默认提取该类脂质支持的加合物。可输入结构来计算目标 m/z，也可直接输入带极性的 m/z。结果以输入目标标记色谱峰和关联二级谱。合成示例包含 PC、LPC 和 PE，可验证导入和导出。

命令行
  python mzml_local.py catalog tests/benchmark_ead_hcd.mzML
  python mzml_local.py analyze tests/benchmark_ead_hcd.mzML --targets tests/benchmark_targets.json --out result.json --csv features.csv
  python mzml_local.py analyze tests/benchmark_ead_hcd.mzML --targets tests/benchmark_targets.json --out result.json --cache sample.parquet
  python mzml_local.py cache tests/benchmark_ead_hcd.mzML sample.parquet

Python 接口
  from mzml_local import analyze_file
  result = analyze_file("run.mzML", [{"head":"PC","chains":["16:0","18:2(9Z,12Z)"],"adducts":["H","Na"]}],
                        sample_id="sample-01", include_catalog=True)

算法与结果
• mzML 扫描目录优先采用通过校验的文件尾字节偏移，缺失时从 XML 建立偏移。目录阶段不解码峰数组。gzip 首先解包成本机临时文件，便于后续随机读取。支持 32/64 位峰数组和 zlib。MS-Numpress 文件需另装 requirements-numpress.txt 中的解码器依赖。Parquet 缓存需 pyarrow，保存元数据和未降噪的质心峰，避免更改分析参数时继承旧滤波结果。--cache 验证原始文件的 SHA-256 指纹。
• Orbitrap 的 MS1/MS2 容差默认为 10/20 ppm。Q-TOF 与未识别型号采用 20/40 ppm。离子阱 CID 显示约 0.28 倍前体 m/z 的低质量截止估算。混合仪器配置优先使用扫描的 ITMS/FTMS 信息。
• XIC 按 ppm 窗二分取峰。多尺度高斯平滑用于寻找局部峰，边界从原始峰形确定，再按梯形法积分。面积单位为强度 × min。M+1、M+2 按理论同位素组成检查，M+0.5017 用于标记多电荷背景。
• 二级谱按 spectrumRef 或最近同极性前置 MS1 关联。DDA 使用前体 m/z 与 RT 范围，宽窗 DIA 使用隔离范围与 RT。纯度采用窗口内目标单同位素强度比例，低于 0.70 标为嵌合。隔离窗缺失时，纯度基于估算的 ±0.5 Da 窗并标明来源。完全共流出的同重组分可能无法通过相关性区分。
• MS2 单帧摄入仅执行绝对强度截断。Q-TOF、ZenoTOF 和未知仪器默认 5 counts，Orbitrap 默认 100 counts。若整帧的最大正强度不高于名义底噪，或 mzML 标记为相对强度／计数率，使用名义底噪和正强度第 5 百分位中的较小值。峰顶单谱选取距 MS1 顶点最近的扫描，同距时选累加强度最高的一帧。
• 同一碎裂模式在色谱峰内按 MS2 ppm 聚类，强度累加，m/z 取强度加权平均。多帧时两个共识谱都剔除只出现于一帧的碎片。净化共识还剔除同时满足 r < 0.70 和顶点偏移超过 max(0.02 min, MS2 中位采样间隔) 的碎片。仅有一帧或相关性不可计算时不作相关性剔除。
• 共识谱后置筛选以本谱基峰和 ±25 m/z 滑窗排名为依据。CID/HCD 采用 0.15% 或 Top-6，EAD 采用 0.02%、Top-8 或 r ≥ 0.75。基峰和相关性条件要求达到有效底噪，局部排名条件要求达到 CID/HCD 2 倍或 EAD 1.5 倍有效底噪。峰顶单谱中的灰色虚线可悬浮查看剔除原因。峰顶单谱和原始共识均可按各自基峰强度叠加净化共识。JSON 保留三轨谱图和峰级过滤溯源。
• CID、HCD 和 EAD 分别建立共识，其他碎裂方式也会单独保留。没有关联 MS2 的目标仍可查看 XIC 和峰面积。
• 共流出加合物按 RT 差 ≤ 0.03 min 且峰形相关 > 0.85 聚簇。每簇选取一个代表面积，疑似 ISF 单独标示并排除代表定量。PC → LPC 可使用目标库中的母体，或结合可能的酰基增量、母体二级胆碱峰和局部共流出推断。Cer 和 DG 目标自动包含 H-H2O。若手动限定加合物，可写 @ H,H-H2O 保留两者。DG 在此用于母离子和源内脱水参考。伪影判据需要结合结构标准品核实。
• 结果含 sample_id、target_name、raw_rt 和 adduct_cluster_id。target_name 标记输入目标，鉴定主峰的名称和 RT 以 identified_lipids 为准。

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

EAD CSV 导出当前筛选范围的理论碎片，EAD JSON 导出完整理论计算结果。

Python 示例
  python lipid_ms.py PC 16:0 "18:2(9Z,12Z)" --ead --precursor H
  python lipid_ms.py LPC 18:0 --ead --sn-position 2
  python lipid_ms.py HexCer "d18:1(4E)" 16:0 --ead --precursor Na

原说明的数值和规则校核
• PS 丢失 87.0320 Da 使用丝氨酸残基 C3H5NO2。游离丝氨酸 C3H7NO3 质量为 105.0426 Da。
• PC 16:0/18:2 的计算值为 489.3214。甘油磷脂两链顺序未知时分别计算两个区域异构体，避免将候选片段当作已确定位点。
• Lyso 按已占据的链位点命名。sn-2 占链、C1 空闲时计算 CH3O· 丢失 31.0184 Da。sn-1 占链时计算酯链丢失。
• Cer t18:1/24:0 的 [M+Na]+ 是 688.6214。附给的 690.6371 对应 t18:0/24:0。Cer d18:1/24:0(2OH) 与 t18:1/24:0 同分子式。三羟基 Cer 的 a/b/c 由 LCB 组成和双键位置动态计算。t18:0/24:0 的钠加合离子生成 m/z 492.4023、462.3918、433.3890，低质量端生成 280.2635、322.2717 和 389.3628。后两种低质量离子要求钠加合母离子。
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
规则源为 rules.json。修改规则或界面后请重建 Easylipid.html。engine.js 为定点计算引擎，index.html、style.css、app.js 为界面源码。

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


RPLC 多链长内标定量

• 启用本功能前安装 numpy、SciPy、scikit-learn：python -m pip install -r requirements.txt
• 网页「RPLC 内标定量设置」接受内标 CSV 或 JSON。内置 PC、PE、SM、Cer 多链长模板用于录入，不代表任何供应商配方。删除样本未加入的示例行，并按批次证书和加样稀释倍数填写进样样品中的最终内标浓度。结果统一以 µM 表示。
• 必填 is_name、lipid_class、concentration、unit，并提供中性 formula 或结构（is_name 可以直接写 PC 15:0/18:1-d7，也可单独指定 structure）。支持 d5、d7、d9 等固定氘代和奇数碳。公式无法按标准亚类推导 DB 时可提供 double_bonds。可填写 adducts（如 H;Na）、rt_min / rt_max（分钟）来约束内标提取。未指定 RT 时，按匹配加合物的最大有效校正面积选内标峰簇。
• 待测物和内标共用原始 XIC 梯形积分。对通过峰形拟合检验的拖尾峰，EMG 用来确定积分边界。边界遇到相邻峰谷、采集结束或仍高于噪声时可在 JSON 检查 right_boundary_limited。Type-I 按实测离子式计算 M0 占比，固定氘标签按完全标记处理。Type-II 仅对已提取、DB 相差 1、实际积分窗口重叠且 M+2 分量位于目标 ppm 窗内的近同重峰递推扣减。 未配置供体按同组成、同加合及多一处双键的理论质量监测。若 M+2 落窗且重叠贡献估计超过受体原 M0 面积的 5%，标记 Potential_Unconfigured_TypeII_Donor 并暂停该离子自动定量。该检查只提供质量和色谱证据，不自动鉴定或扣减。
• 默认使用每个分子簇的代表加合离子。开启合并时，对同极性、同色谱峰的加合物求和，内标使用相同的加合物组合。如果无匹配内标，浓度保持空白并标记 No_Matching_Internal_Standard。校准依有效内标数使用 Ridge、分段线性或单内标，超过保留时间覆盖范围时仅钳制 RT，保留目标双键数。超出 Ridge 双键数支持域时标记 DB_Outside_Calibration_Range。JSON 保存积分窗口、同位素扣除、有效内标、离群值和匹配组合。
• 采集首尾截断、半高宽内少于 3 个真实采样点，或存在无法安全校正的 Type-II 干扰时，保留峰和积分诊断，禁用该峰浓度和内标校准资格。半高宽内 3–4 点标记 Low_Sampling_Density。相邻峰谷限制单独记录。采样点阈值是初始设置，需用真实仪器 QC 验证。
• 定量优先采用有有效匹配内标的离子。相同实测峰顶扫描与质心使用同一 signal_id。一个信号无法同时作为待测物和内标，也不会因多个输入目标而重复定量。
• 网页可下载「定量审计 CSV」。命令行 analyze 支持 --quant-audit-csv 文件（需同时提供 --internal-standards）。按 Feature_ID 与 Calibration_ID 连接原始 XIC 面积、积分后 M0、同位素扣减明细、合并定量面积、有效内标锚点和剔除记录。校准诊断附独立 RT 数、支持范围、最大间隔和 Ridge 留一相对误差（实测/预测−1）。
• 网页与命令行共用峰顶单谱、原始共识和净化共识三轨谱图。相同质量窗复用 MS1 XIC 缓存。gzip 解包需要足够的本地临时空间，单条峰数组解码上限为 64 MiB。上传上限不代表实测处理容量。
• 大文件：网页对大结果先显示保留局部极值和端点的 XIC 预览，点击特征再加载该峰的完整三轨谱图。「完整 JSON」从服务器分块下载所有原始结果点；勾选扫描目录时，目录也在完整下载中。预览只影响显示，积分和定量始终使用完整 XIC。
• 处理大文件时，网页上传、gzip 解包、磁盘映射 XIC 和完整报告会使用系统临时目录。若临时盘不足，可用命令行直接分析已在本机的 mzML，省去网页上传副本。XIC 矩阵超过 64 MiB 后自动转入临时磁盘。正常结束或用下一份结果替换时会释放相应临时文件。
• 复现容量基准：python tests/benchmark_large_mzml.py large.mzML --generate 18000
  接着运行：python tests/benchmark_large_mzml.py large.mzML
  生成约 4.40 GiB 的模拟文件，包含 18,000 帧 MS1 和 72,000 帧 MS2。脚本打印处理耗时、进程峰值工作集和结果摘要。这个基准的 m/z 与信号为模拟数据。
• 只有相邻已知单位的 MS1 扫描能唯一确定时间时，才自动补齐缺失的 RT 单位。缺乏可验证时间信息的扫描会跳过，缺少 MS1 RT 时定量会停止。
• 命令行示例：python mzml_local.py analyze sample.mzML --targets targets.json --internal-standards standards.csv --out result.json --csv features.csv


下游通路分析
------------
在 mzML 页面用「下游通路分析」打开平台快捷入口，上传文件前即可访问官网。可下载 m.z,r.t,Peak_Area 特征 CSV（RT 为分钟）或复制 m/z 列表。访问外部工具只打开官网，样本数据和导出文件仍留在本机。MetaboAnalyst 的 Mummichog 峰列表还需要 p 值等统计量，可在对齐多样本并分组比较后按官网格式整理。

网页默认启用 FCG，并把完成证据分级且未标记为疑似源内裂解的结果写入 identified_lipids。通路适配器同时接收 MS1 特征以及鉴定后的名称、分配峰面积与浓度。采集截断或欠采样时可保留名称与异构体占比。缺少可报告浓度时，通路浓度列留空。

脂质名称按去除首尾空格后的 lipid_name 去重。各样本各占一列，同名同样本的记录使用峰面积最大的有效记录，缺测留空。峰面积与浓度分别导出为带 UTF-8 BOM 的 CSV。浓度记录需提供 concentration_unit（或通过 identified_lipid_concentration_unit 提供数据集级单位），导出统一换算为 µM。外部平台需要样本分组时按该平台官网模板补充。


【FCG 定性及异构体分配】
• 可在 mzML 页面关闭 FCG，命令行使用 --no-identification。仅输入 m/z 时跨支持的类别和加合物检索，输入命名目标时以其类别和加合物约束候选。当前候选覆盖 PC、PE、LPC、LPE、SM 和 Cer，候选空间为直链、普通酯链和 O-/P- 醚链，脂肪链为 C4–C36、每链至多 8 个双键，鞘氨醇长链碱基为 C12–C26。EAD 规则用于可检索的 H、Na 加合物。
• FCG 使用净化共识谱与真实母离子质心。匹配得分使用平方根强度，解卷积使用线性强度。镜像图横轴下方是命中的理论碎片，绿线表示有共现证据。双键位置需要两侧的 EAD 梯级。共同洗脱的位置异构体使用差异断键窗口估计比例。诊断窗口至少需要 2 个命中，且最高峰达到 3 倍该谱绝对底噪及可选的 minimum_diagnostic_counts。低信号或不能唯一分配时保留已支持的结构。
• build_ead_diagnostic_basis() 返回有序候选名称、精确质量窗口、按列归一化的分支响应矩阵、条件数和逐键三联峰。仅几何构型不同的候选共享自由基响应，因此无法凭该矩阵拆分同位点 Z/E 混合物。对于双键位置不同的混合物，在同一电子动能采集且诊断三联峰可区分时，用各自的 D̄ 判别。未标定时可用 6–16 eV 内的默认阈值（Z < −0.10，E > 0.05），应结合实物标准确认。
• 可在网页上传或用 --fcg-settings 指定 JSON。下例中的数值只是格式示例。fragment_responses 的 peaks 填纯标准取得的 [m/z, 线性碎片响应]，不同异构体的响应须以同一校正 MS1 面积和采集曝光归一。geometry 的 e_min、z_max 用于 D̄ = (I_H-loss − I_radical)/(I_H-loss + I_radical)。两阈值之间保留未知构型。
{
  "precursor_ppm": 8,
  "assume_equal_response": false,
  "minimum_diagnostic_counts": 0,
  "branching_ratios": {"allylic":2.3,"saturated":1.0,"vinylic":0.15,"double_bond":0.0},
  "fragment_responses": [
    {"lipid":"PC 16:0/18:1","mode":"EAD","adduct":"H","peaks":[[491.3370,2.0]]},
    {"lipid":"PC 18:1/16:0","mode":"EAD","adduct":"H","peaks":[[465.3214,1.0]]}
  ],
  "geometry": [
    {"head":"PC","adduct":"H","chain":"18:1","position":9,"energy_ev":10,"z_max":-0.2,"e_min":0.2}
  ]
}
• EAD 双键异构体用 SciPy 非负最小二乘拟合。默认使用峰顶附近的高纯度扫描，矩阵条件数超过 25、相对残差超过 0.30 或诊断信号不足会保留合并物种并标记拒识原因。
• 网页与命令行可选择 full_scan_traceable、top1_only、equal_response 或 calibrated_no_provenance。后三者可作消融对照。命令行选项为 --deconvolution-mode。
• fragment_responses 支持每个异构体的纯标准响应。响应应使用与样品匹配的加合物、EAD 条件和相同的每摩尔尺度。branching_ratios 可提供按断键类别的标定。开放检索中校准覆盖不完整时使用统一的默认响应模型，不混用不同响应尺度。已知成分面板的盲配实验可显式设置 ead_closed_calibration_panel=true，将对应 EAD 候选限定在已校准面板。
• 默认为未知异构体响应保留相对估计。异构体浓度还需要响应校准、RPLC 内标校准、合格的 XIC、同一分子式及单一可校准加合物。
• 只有实测 m/z、保留时间和局部 XIC 峰形能支持的兄弟加合物会绑定到同一洗脱组。共洗脱锚定保留各加合物自己测到的峰顶 RT。距离洗脱组过远且只有低层级证据的匹配可在原始特征中核查。
• CSV 按候选异构体展开。同一特征的 id 和原始峰面积会重复，可用 Allocated_Corrected_Area 核算实际分配。完整 JSON 含各候选的证据、协同碎片、构型 D̄ 和质控状态。
