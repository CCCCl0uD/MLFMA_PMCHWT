# 统一运行统计的编译验证

在项目根目录执行 `./tests/build_run_statistics.ps1`，仅编译链接 serial 与 OpenMP 两个版本，不执行任何 EXE。依赖 MSVC x64 与 Windows SDK；统计类本身不依赖 Eigen 或 Boost。产物写入已忽略的 `output/run_statistics/`。

`run_statistics_validation.cpp` 为后续明确授权运行准备以下检查：

- 最新标签宽度、字段顺序和空行，以及 ILUT/GMRES/Solver 三行的用户样本算术。
- 不同极化记录隔离，共享 Octree 只展示一次；算法内存不与因子 payload 重复累加。
- Geometry 多帧共享装配只展示一次，setup 在 H/V 合计中只计一次；树、矩阵、因子内存保留采样最大值而不按帧相加。
- 多帧近场总内存最大值来自同次 values+ids，未测值与 disabled 不冒充实测零。
- 状态计数保留内部但不输出到 GMRES 行；正常、异常和普通未完成阶段分别计数。
- 未创建 Solver 子范围的失败场景仍保留共享树样本；计算失败、统计不完整和运行尚未结束分别标注。
- GMRES 初始化异常的未测时间、初始物理 skipped 的实测零迭代、已经花费的 setup 及 CGS 的不适用指标保持区别。
- 计时 stop 幂等、RHS fail 幂等，日志最终写入一次；挂起的 cout/cerr 行在报告前完成。

测试程序只使用合成记录、内存字符串流和一个临时日志文件，不读网格、不进行散射算例。按本轮约束只编译链接，不能将编译成功写成上述运行断言已通过。
