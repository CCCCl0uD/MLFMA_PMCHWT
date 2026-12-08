# NAS 多目标读取与 RWG 基函数生成：实施与验证

日期：2026-10-27。

## 实施结果

保持 [MyStruct.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MyStruct.h) 逐字节不变，修复了 NAS 中顶点、面片交替排列导致的顶点指针失效。合法的单文件多目标网格现在与单目标使用同一套读取、生成和求解流程。

### 读取器

[NASReader.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NASReader.cpp) 先保存全部节点及原始面片编号，节点存储完成后才绑定面片指针。支持面片前向引用；通过编号映射替代逐面片扫描全部节点。

输入校验集中在读取过程中：检查编号格式与唯一性、坐标有限性、节点引用、不同顶点以及面片有效几何。失败时保留调用方原有节点、面片和来源旁表；成功后通过不抛异常的交换提交。

新增 [MeshReadReport](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NASReader.h) 保存每个面片的 PID 和原文件行号，不增加几何结构体字段。旧三参数读取函数仍保留。

本轮支持当前 CADFEKO `GRID*` 长字段及续行、小字段 `GRID`、小字段/逗号格式 `CTRIA3` 和逗号格式 `GRID`；数值支持 E/D 指数及紧凑指数。显式非零 CP、坐标系卡片、INCLUDE、四边形和体单元等不在支持范围内，遇到已识别的这些记录会报错，不进行自动坐标变换或网格转换。

### RWG 生成器

[RWGGenerator.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RWGGenerator.cpp) 统一完成拓扑分析，读取器不再维护第二套边表。生成器接收读取器已校验的有效网格，直接使用其几何数据，不重复判空或重复计算面片几何。

实现内容：

- 保留按原始节点 ID 对排序的边遍历和原有正负面约定，生成连续的全局 `rwgid`。
- 直接保存边的两个端点和自由顶点，消除生成每个基函数时扫描全部节点的开销。
- 记录连通分量、分量 V/F/E、候选 RWG 数量、边界边、三面及以上共边和绕序冲突。
- 拒绝重复三角形、不支持的非流形边及零 RWG；使用 `RWGBase{}` 初始化条目。
- 闭合模式另外检查边界、绕序和顶点邻域，避免将只共用一个节点的多个壳体误判为普通闭合流形。

旧三参数入口仍允许边界，并在摘要中输出边界数量；扩展入口通过 `RWGOptions.requireClosedSurface` 选择闭合要求。

报告语义采用精简约定：`RWGGenerationReport` 描述**本次生成尝试**。失败时 `success=false`、`error` 和可获得的拓扑统计可读，`rwgComponentIds` 为空，原 `result` 保留。报告中的分量 `rwgCount` 此时是双面共边候选数，不代表已经交付的基函数。成功时才可将该报告的 RWG 归属与新 `result` 一起使用。

这使失败诊断不需要额外一层复制、异常包装或隐含的全局状态。来源旁表和拓扑报告均由调用方持有；报告里的面片下标可直接关联来源 PID 和行号。

### 调用入口与错误处理

[main.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp) 和 [BatchRunner.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h) 使用相同的扩展接口：EFIE 允许内部边 RWG，当前 CFIE/PMCHWT 要求闭合。入口只处理返回值，不再重复检查空容器或重新验证同一网格。

读取和生成未新增 `try/catch`。RWG 生成和导出的原有“抛异常再立即捕获”路径改为直接返回错误；资源分配异常按 C++ 正常机制传播。批处理原有任务级异常处理保留。

本轮按用户对防御范围的约束，采用“生成器输入来自成功读取、其存储在使用期间保持有效”的前置契约，没有新增任意外部网格的指针归属检测、旁表版本/快照框架、分配失败注入或通用维度防溢出框架。未引入可配置近退化容差，避免未经确认改变现有有效网格的接受标准；零面积和非有限几何已拒绝。这些扩展如需实施，应另行确认。

## 验证

测试文件：[nas_rwg_validation.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/nas_rwg_validation.cpp)。

复现命令：

```powershell
powershell -ExecutionPolicy Bypass -File .\tests\run_nas_rwg.ps1
```

脚本使用 MSVC C++17、`/W4` 和 AddressSanitizer。真实样本默认位于仓库同级 `DATA`，也可使用 `-DataRoot` 指定路径。

已通过：

| 场景 | 结果 |
| --- | --- |
| 双四面体：全部点后全部面、逐目标交替、面片先于顶点 | 均为 2 个分量、12 个 RWG；边和支撑面编号一致。 |
| 64 个逐目标交替排列的四面体 | 256 个节点、256 个面片、64 个分量、384 个 RWG；面片及基函数引用均指向最终存储。 |
| 长字段、任意匹配续行标签、小字段、逗号格式及 E/D/紧凑指数 | 读取正确；长字段续行之间允许注释和空行。 |
| 重复节点/面片 ID、缺失节点、重复顶点、退化面片、NaN、非零 CP、超范围 ID、断续行、不支持单元、无效数值、空网格 | 返回失败，原网格与来源旁表保持不变。 |
| 三面共边、重复三角形、零 RWG、闭合模式下开放曲面/绕序错误/多扇区顶点 | 拒绝生成；已有 RWG 结果保留。 |
| 开放双三角形与旧接口 | 允许边界时生成 1 个 RWG；闭合模式拒绝。 |
| 0.5 m 立方体 | 3,402 个 RWG，面片总面积 1.5 m²。 |
| 球体 | 8,127 个 RWG。 |
| 四球锥原始文件 | 完整读取 4,875 个节点、9,886 个面片；识别 4 个分量和 160 条三面共边，准确拒绝生成。 |

AddressSanitizer 未报告内存访问错误。日志：[validation.log](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_validation/validation.log)。这些检查覆盖实际存储引用和失败状态，未模拟内存耗尽异常。

完整程序使用本机 MSVC 14.51 工具链、C++17、OpenMP 和现有 Boost 头文件直接编译链接成功。MSBuild 的自动 SDK 元数据发现受本机目录访问限制，未修改工程配置来绕过该问题。直接编译日志：[build_cli.log](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_validation/build_cli.log)。其中存在原有 OpenMP `collapse` 警告，非本次修改引入。

实际批处理入口运行了逐目标交替排列的双四面体：MoM/CFIE、12 个 RWG、两个极化均完成 GMRES 求解及 RCS 导出。该检查验证调用链接入，不作为物理精度基准。日志：[integration.log](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/nas_rwg_validation/integration.log)。

## 仍需单独处理的模型问题

四球锥原文件的三面共边没有被删除或任意配对。当前普通双三角形 RWG 实现会拒绝该网格，需要根据原始 CAD 的实际含义修复外表面或另行设计连接基函数。

多介质区域 PMCHWT 的内部算子作用范围没有改变；本次完成的是 NAS/RWG 读取与生成链路，不代表多区域电磁建模已经实现。
