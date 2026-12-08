# NAS 多目标读取与 RWG 基函数生成：ponytail 审查

日期：2026-10-27；模式：ponytail full。仅审查并记录意见，未修改生产代码、测试源码或原方案。

## 结论

**两阶段读取是必要且有效的修复；当前实现的主要冗余集中在无人使用的报告数据、为统计单独建立的容器，以及开放曲面路径上无条件构建的闭合检查辅助数据。** 不应为了减少行数删除输入校验、失败时保留原数据、非流形诊断或回归测试。

还确认了一项应优先修复的正确性问题：全局 RWG 非空，并不能保证文件中每个独立分量都被离散。EFIE 模式下，一个没有任何 RWG 的分量可以被静默遗漏。

部分扩展本来就写在之前的方案里。因此，本报告既审查代码，也反查方案是否扩大了最初问题的范围；不把“实现遵循了方案”当成所有设计都必要的证据。

## 审查范围与依据

核对了两个方案/实施文档，完整阅读并追踪以下文件及调用：

- [NASReader.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NASReader.h)、[NASReader.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NASReader.cpp)：解析、校验、指针绑定和来源旁表。
- [RWGGenerator.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.h)、[RWGGenerator.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp)：拓扑、统计、报告和生成。
- [main.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp)、[BatchRunner.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h)：实际生产调用及结果使用。
- [nas_rwg_validation.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/nas_rwg_validation.cpp)、[run_nas_rwg.ps1](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/run_nas_rwg.ps1)：测试覆盖和运行依赖。

已检索全部相关调用和报告字段的读写。以下“没有消费者”限定为当前仓库的生产代码；测试读取字段不等同于产品需要该字段。

## 1. 先修正确性：不能只检查全局 RWG 数量

**[P1] 某个分量完全没有未知量时，整体仍可成功求解。**

位置：[RWGGenerator.cpp:159](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:159)。当前只检查全局 `rwgCount == 0`；虽然已在[第 138 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:138)统计各分量候选数，却没有使用它判断每个分量是否可离散。

复现输入由一个闭合四面体和一个空间分离的独立三角形组成，使用 EFIE、普通内部边 RWG。实际批处理输出为：

```text
NAS file read, points: 7, faces: 5
Mesh components: 2, boundary edges: 3, non-manifold edges: 0
RWG basis generation done, total: 6
[Task 1] DONE
```

这 6 个 RWG 全部属于四面体。第二个分量没有任何电流未知量，却没有被拒绝，两个极化仍完成求解和导出。当前全文件散射结果因而遗漏了一个已接受的几何分量。

建议：在生成器完成分量统计后，检查每个分量是否至少有一个可用 RWG；不满足时说明分量及相关 EID，并拒绝当前离散。不应在调用处再加一套检查，也不应为了接受该输入直接引入半 RWG。若产品要允许用户明确排除某分量，应作为单独的选择机制，而不是静默忽略。

现有[孤立三角形测试](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/nas_rwg_validation.cpp:223)只覆盖全局没有 RWG，没有覆盖“有效分量与零 RWG 分量混合”。应补这一条回归。**分量 `rwgCount` 可直接服务这项检查，不应与纯展示统计一起删掉。**

复现文件：[mixed_components.nas](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_ponytail_review/mixed_components.nas)；配置：[mixed_config.txt](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_ponytail_review/mixed_config.txt)；日志：[mixed_integration.log](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_ponytail_review/mixed_integration.log)。本轮只复现，未修代码。

## 2. 当前代码中可精简的部分

### 2.1 闭合检查的辅助数据不应在 EFIE 路径上构建

位置：[RWGGenerator.cpp:65](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:65)、[第 80 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:80)、[第 93 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:93)。

`vertexFaces` 和每面三邻居的 `neighbors` 都无条件建立，但其读取仅发生在[第 161 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:161)开始的 `requireClosedSurface` 分支。EFIE 的生产调用将该选项设为 false，这些哈希插入、邻接写入和存储在该路径上没有用途。

建议把这两项数据的构建与使用放进同一个闭合检查块，复用已经存在的边表。这里应精简的是**不适用路径上的工作**，不是删除闭合顶点邻域检查，也不需要抽出新的通用网格验证类。`localEdge` 等仅为这一步服务的信息，也应跟随实际用途安排存储。

`neighbors` 单是索引负载就占 `3F × sizeof(size_t)` 字节，另有 `vertexFaces` 的关联数据。这里只说明可以消除的存储，没有测量加速比例。

### 2.2 每个 RWG 的分量数组没有生产消费者

位置：[RWGGenerator.h:36](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.h:36)、[RWGGenerator.cpp:194](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:194)、[第 218 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:218)。

`rwgComponentIds` 为每个基函数分配一个条目，但当前 MoM/FMM/MLFMA、RCS 和两个生产入口都不读取它。它不参与共边配对、未知量编号或目标间耦合。它目前主要增加了报告字段、分配/填充、交换/清理及对应测试约束。

建议从最小修复规格中取消“必须返回每个 RWG 的目标归属”。如果没有明确的目标级输出或区域算子需求，可连同该数组的构建和只针对该字段的测试一起精简。内部面片分量信息和分量可离散性检查仍需保留。

注意：该字段是旧方案要求的扩展，所以这里是在收缩方案，不是指出实现没有遵守方案。将来若确实需要目标级电流输出，再按实际消费者增加；不能把已有测试当作当前产品需求的唯一证明。

### 2.3 为一个未使用的顶点数统计建立了整套哈希集合

位置：[RWGGenerator.cpp:123](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp:123) 至该统计循环结束；字段见 [RWGGenerator.h:16](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.h:16)。

`componentVertices` 为每个分量建立 `unordered_set<int>`，再遍历所有面片插入三个顶点，最终只填充 `vertexCount`。当前生产代码和测试均没有读取这个字段；摘要日志也只打印分量数量，不打印分量 V/F/E。

建议取消无消费者的 `vertexCount` 统计及其集合；`faceCount`、`edgeCount` 也按是否有真正的报告输出决定保留，不要让纯展示字段迫使核心流程增加容器和遍历。保留上一节指出有实际校验价值的分量 `rwgCount`。

不能简单改成“按某个节点所属的第一个分量加一”，那会改变共节点多分量情况下的计数含义。当前根本问题是没有统计需求，不需要换一种同样多余的计数算法。

### 2.4 两个生产入口接收报告后没有读取

位置：[main.cpp:186](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp:186)、[第 195 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp:195)，以及 [BatchRunner.h:560](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:560)、[第 569 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:569)。

`meshReport` 和 `rwgReport` 在两个入口都只声明并传入，没有后续读取。PID/源行号没有进入现有调试面片文件；异常边的控制台输出由生成器内部完成。因此，这些变量没有产生调用层的功能价值。

建议先明确旁表的消费者：需要源行号诊断就实际使用；只需要成功/失败就不要让每个调用方持有完整报告。来源旁表不是解决指针失效的必需条件，`RawFaceRecord.sourceLine` 在读取阶段用于定位错误则应保留。

这里有两个不能忽略的依赖：

- 改回读取器旧三参数入口，只是移除调用方变量；该包装内部仍创建、填充并丢弃报告，**不能宣称这样已经节省了报告分配**。真正精简需要同时决定哪些旁表应构建、哪些接口需要保留。
- 生成器的旧三参数入口默认允许边界。不能为了删除 `rwgReport` 就把 CFIE/PMCHWT 直接切回旧入口，否则会丢失闭合要求。应在同一轮接口整理中保留明确的表面策略，而不是新增一串仅用于绕过报告参数的包装函数。

这些删减不要求修改 `MyStruct.h`。

## 3. 方案中超出最小修复、但不宜直接删掉的内容

| 内容 | 审查意见 | 精简边界 |
| --- | --- | --- |
| 小字段、逗号格式及 D/紧凑指数支持 | 不是修复当前 CADFEKO 多目标悬空指针的必要前提，属于格式兼容扩展。 | 已经实现并测试，不能在未确认输入范围前直接删除。后续不再把完整 NAS 兼容作为读取修复的前置条件；保留已声明支持格式的正确解析。 |
| 闭合表面与顶点扇区检查 | 普通多目标 RWG 配对不需要一个完整网格体检框架，但当前 CFIE/PMCHWT 有明确的表面前提。 | 保留适用检查，收回到对应模式，不因为输入少见就直接删除。 |
| PID/行号旁表和完整分量报告 | 对追溯、目标级输出可能有用；“不改结构体”只是实现约束，不自动形成这些输出需求。 | 先落实消费者；本次目标不需要的字段不应强制保存在每次求解中。 |
| 独立 `MeshDiagnostics`、网格快照/版本、跨网格地址归属检测 | 旧方案[第 5.0 节](D:/MyCode/PMCHWT_MLFMA/MLFMA/docs/NAS多目标读取与RWG基函数生成_排查与解决方案.md:168)列为接口/安全设计的一部分，后续第 10 节已明确没有落地。 | 属于尚未实施的扩展，不应再作为本轮必须补齐的代码。外部调用若将来不再受控，再按用户确认后的需求设计。 |
| 多区域 PMCHWT、广义连接基函数、自动焊接/修复网格 | 是独立物理建模和网格处理任务。 | 只保留当前能力边界说明；不把这些工作塞进本次读取修复，也不删除“当前仍未支持”的限制说明。 |

原方案保留了历史排查、历次审核和实施更新，本身不是运行时开销。不过[第 9 节](D:/MyCode/PMCHWT_MLFMA/MLFMA/docs/NAS多目标读取与RWG基函数生成_排查与解决方案.md:367)的部分“必须”与[第 10 节](D:/MyCode/PMCHWT_MLFMA/MLFMA/docs/NAS多目标读取与RWG基函数生成_排查与解决方案.md:471)的实际契约不同。后续维护建议保留一份简短的当前契约，把旧代码行号、探索路线和条件性扩展归档；无需继续反复扩写同一份实施规格。

## 4. 不应误判为多余的部分

- **`RawFaceRecord`、局部完整节点存储及延迟绑定**：直接修复根因，不能换回边读面片边保存可能失效的顶点地址。
- **编号映射与排序边表**：消除线性查找，支持不连续 ID，同时维持全局编号顺序。不能为了少几行换成依赖连续编号或哈希遍历顺序的实现。
- **输入边界校验**：缺失/重复编号、错误数值、退化面片、续行错误及不支持的坐标系必须处理。`parseInteger/parseReal` 校验不同字段，不是对同一条件反复判空。
- **局部构建再交换**：保障失败不留下半成品，不是多余的事务框架；现有实现没有新增一层通用事务对象。
- **重复三角形、非流形边和可离散性检查**：真实输入已经有 160 条三面共边；删掉检查会重新出现静默缺失，而不是使程序正确支持多目标。
- **闭合选项和旧接口兼容入口**：EFIE 与当前闭合体方程有不同前提；兼容包装有实际作用。旧签名中未使用的 `points` 参数也不能未经接口评估就删除。
- **公共边端点/自由顶点随邻接记录保存、`RWGBase{}` 初始化、公共边新计算结果校验**：避免重复查找或未初始化字段，不是重复面片验证。
- **三种排列、64 目标存储扩容、失败保留、正常单目标回归与 ASan**：覆盖本次解析和生命周期修改的真实风险。测试行数多于修复核心，不能据此删掉这些覆盖。

同一份边表上的统计遍历不等于重新验证了一遍输入；入口读取返回值后继续读取生成返回值也不是重复判空。当前生成器和读取器均没有新增 `try/catch`，不要为了执行用户的简洁要求而删掉必要的错误分支。

## 5. 测试可精简的耦合及缺口

**外部真实数据不应成为所有自包含回归的硬依赖。** [测试主入口](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/nas_rwg_validation.cpp:116)要求数据目录，[第 242 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/nas_rwg_validation.cpp:242)开始无条件读取仓库同级数据；[运行脚本](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/run_nas_rwg.ps1:6)默认指向该外部目录。新环境即使能构造全部小样本，也会因为缺少这三个真实文件而整体失败。

建议保留自构造样本作为可独立运行的核心回归，真实立方体/球体/四球锥作为显式提供数据目录时的集成检查，复用已有 `DataRoot` 参数即可，不需要再做测试配置框架。不要删除这些真实样本所验证的已知数量，只需分清测试层次。

此外，[第 83 行](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/nas_rwg_validation.cpp:83)调用生产 `CalculateTriangleCenter` 再比较缓存值，能检查引用与缓存一致性，但不能独立证明中心公式正确。如果声称验证几何公式，应增加一个有解析期望值的小样本；不必为此重复创建整套几何算法。

首先应补的测试是第 1 节的混合分量案例。它比再增加一组无人消费的报告字段断言更有价值。

## 6. 最小完整版本及删减顺序

最小完整的数据流应是：

```text
解析支持范围内的 NAS → 保存全部节点/原始面片
→ 一次校验编号、引用和几何 → 绑定稳定存储
→ 建立排序边邻接 → 按方程检查拓扑及每个分量可离散性
→ 构建统一 RWG → 成功后交付
```

建议按此顺序处理后续代码，而不是一次“大重构”：

1. 先修复并测试混合分量中的零 RWG 漏检，利用已有分量计数。
2. 将顶点扇区辅助数据限制在闭合模式；去掉只为未使用顶点数统计建立的集合。
3. 确认报告实际用途，整体精简无人使用的每 RWG 归属和生产入口报告接收；同时保持表面策略及兼容调用。
4. 保留已支持格式和核心错误处理，把新增兼容与低概率防御从本次修复范围中分离。
5. 让核心测试独立于仓库外部数据；保留真实数据集成检查和必要的内存安全检查。

每步都应保留：合法交替排列多目标可用；失败时旧数据不变；四球锥三面共边仍准确诊断；单目标计数不变。本轮没有执行这些删减，也没有给出未经实施验证的预计删行数或加速比例。

## 本次验证与限制

重新执行现有 MSVC C++17 `/W4` + AddressSanitizer 回归，结果为 PASS；[validation.log](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_validation/validation.log)未报告内存访问错误。另用上一轮已编译的完整程序运行混合分量复现，确认了第 1 节的遗漏；未重新进行完整程序编译或电磁精度验证。

检查前后对生产代码、测试源码和工程配置进行了文件哈希核对，保持不变；本轮新增审查文档及输出目录下的复现材料。未删除任何功能或校验，未修改 `MyStruct.h`，未检查未知外部调用方。
