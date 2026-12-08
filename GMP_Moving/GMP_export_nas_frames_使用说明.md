# 根据运动路径逐帧导出 NAS 网格

工具文件：`GMP_export_nas_frames.m`，不需要 Aerospace Toolbox 或 Robotics Toolbox。

## 1. 运行方法

在 MATLAB 中打开 `GMP_export_nas_frames.m`，点击 **Run**，默认读取：

- 初始网格：项目目录下 `x64/Release/300MHz_01_single.nas`。
- 运动路径：`GMP_Moving/moving_path_climb.txt`。
- 输出目录：`GMP_Moving/300MHz_01_single_frames`。

也可以在命令窗口指定输入和输出位置：

```matlab
cd('D:/MyCode/PMCHWT_MLFMA/MLFMA/GMP_Moving');

GMP_export_nas_frames( ...
    'D:/MyCode/PMCHWT_MLFMA/MLFMA/x64/Release/300MHz_01_single.nas', ...
    'D:/MyCode/PMCHWT_MLFMA/MLFMA/GMP_Moving/moving_path_climb.txt', ...
    'D:/MyCode/PMCHWT_MLFMA/MLFMA/output/climb_nas_frames');
```

可以修改函数开头的三个默认路径。函数也可返回每一帧的完整文件名：

```matlab
frameFiles = GMP_export_nas_frames(initialNasFile, movingPathFile, outputDir);
```

输出目录必须不存在或为空，已有文件会使导出停止。需要重新导出时，请指定新的输出目录。输入 NAS 和路径文件不会被修改。

## 2. 输入格式和单位

轨迹文件保持现有八列格式，每行对应一帧：

```text
# time_s x y z qw qx qy qz
0.0 0.0 0.0 0.0 0.98195638673142183 0 -0.18910752115495127 0
0.5 2.5 0.0 1.0 0.98195638673142183 0 -0.18910752115495127 0
```

时间单位为秒，位置和 NAS 坐标均为米。脚本不会自动判断或换算毫米与米。时间必须严格递增，可以不等间隔；四元数按 `[qw qx qy qz]` 排列，表示从目标自身坐标系到全局坐标系的姿态。脚本会归一化非零四元数。

输入 NAS 支持自由字段 `GRID,...`、固定 8 字符字段 `GRID`、固定 16 字符字段两行 `GRID*`，以及三角形 `CTRIA3`。支持 `E`、`D` 指数和 Nastran 的省略 `E` 写法，如 `1.2-3`。节点坐标系 `CP` 必须为空或为 0。不支持 `INCLUDE`、`GRDSET`、`CORD*` 坐标系定义和其他面/体网格。

## 3. 每帧如何变换

脚本与当前程序的 `MovingTarget::GeometryPose::apply` 保持一致：

```text
P_frame = R(q_frame) * P_initial + position_frame - position_first
```

- 每帧都从初始 NAS 坐标计算，避免前后帧连续累乘产生误差。
- 旋转中心为 NAS 坐标原点 `[0,0,0]`，不会自动改为模型质心。
- 四元数是每帧的绝对姿态。首帧四元数也会生效，首帧导出的网格可能已经发生旋转。
- 平移采用相对首帧的位置差。即使路径初始位置不为零，也不会直接把该初始位置加到 NAS 网格上。

例如目前的爬升路径从 `[0,0,0]` 出发，速度为 `[5,0,2] m/s`，间隔 `0.5 s`，持续 `10 s`：共导出 **21 帧**，首帧时间为 `0 s`，末帧为 `10 s`，末帧平移量为 `[50,0,20] m`。每一帧同时应用路径中用于机头沿爬升方向的姿态。

若 NAS 由多个物体组成，整个网格执行相同的刚体变换；本工具不为不同物体分别设置轨迹。

## 4. 输出内容

```text
300MHz_01_single_frame_000001.nas
300MHz_01_single_frame_000002.nas
...
300MHz_01_single_frame_000021.nas
frame_index.txt
```

编号从 1 开始。`frame_index.txt` 为 UTF-8 编码的制表符分隔文本，列出 `frame`、`time_s`、`nas_file`，用于确认每个网格对应的时刻。

输出节点统一写成自由字段 `GRID`，坐标使用 17 位有效数字。保留原节点编号、`CD/PS/SEID` 字段、三角形编号、PID、节点连接顺序，以及其他原有卡片和注释；原 `GRID*` 坐标续行会被消费，其注释仍保留。输出换行统一为 LF。

用途为运动网格的显示、检查和后续导入。若输入文件还包含载荷或边界条件，这些卡片仅保留原文，不随网格旋转。导出过程中发生写入错误时，会删除当前未写完整的文件，之前已完成的帧会留在输出目录中。

## 5. 导入批处理逐帧计算

批处理已增加 Geometry Moving 的逐帧 NAS 输入选项。将上面的导出目录交给程序，同时保留生成这些帧所用的运动路径：

```ini
use_geometry_mlfma_moving = 1
use_moving_nas_frames = 1
moving_nas_frames_dir = D:\MyCode\PMCHWT_MLFMA\MLFMA\output\climb_nas_frames
moving_path_file = D:\MyCode\PMCHWT_MLFMA\MLFMA\GMP_Moving\moving_path_climb.txt
```

其余频率、雷达、积分方程和求解参数按现有 Geometry 配置设置。新开关默认关闭；开启后忽略 `nas_files`，不再要求原始 NAS 存在。程序从 1 到 N 按文件帧号读取，每帧独立生成 RWG、八叉树及矩阵，再计算 H/V；不再次旋转、平移或居中。轨迹仍用于时间、目标参考位置、雷达视线和距离相位。

批配置中的 `moving_nas_frames_dir` 和 `moving_path_file` 也可以使用相对路径，均以**该批配置文件所在目录**为基准，例如 `frames\climb_nas_frames` 和 `paths\moving_path_climb.txt`；允许 `..\shared\...`，不随启动目录变化。NAS 普通模式的 `nas_files` 使用相同基准。此规则仅用于 C++ 批配置，不改变 MATLAB 命令窗口中函数参数的路径规则。

一个目录只放一组 `<前缀>_frame_%06d.nas`；编号须从 1 开始连续，帧数须等于轨迹有效状态数。`%06d` 是至少六位，超过 999999 后可以增长。目录内其他 NAS 或不合约定的帧名会报错；非 NAS 文件不参加发现。`frame_index.txt` 可以保留，存在时程序核对文件名、帧号和时间，不能用它代替轨迹。

结果写在帧目录，以序列前缀命名，包含 `_NasFrames` 标记。`frequencies` 每频输出 H/V 两个文件；`frequency_range` 汇总为 H/V 两个文件。数据仍为 Geometry 的 14 列，`idx` 从 0 开始，因此 NAS 帧号等于 `idx + 1`；多频汇总先选频率块再分析慢时间。

逐帧 NAS 及本轮相对路径扩展均已通过 Release x64 编译，检查源码仅编译为目标文件，未执行验证程序、MATLAB 测试或电磁仿真。完整约定及历史编译记录见[逐帧 NAS 文件夹输入方案](../docs/批处理运动目标_逐帧NAS文件夹输入修改方案.md)，路径规则及本轮构建记录见[统一相对路径说明](../docs/批处理路径参数统一支持相对路径修改方案.md)。

## 6. 原导出脚本的历史验证记录

在 MATLAB R2025a 中通过 Code Analyzer 静态检查及 `tests/test_GMP_export_nas_frames.m` 合成小网格测试。测试覆盖三种 GRID 格式、绝对姿态和相对位移、元数据与原始注释字节保留、中文文件名索引、输出保护及无效输入拒绝。

以上为导出脚本原有的历史验证记录，不代表新增 C++ 帧输入功能已经通过测试。本轮未批量导出用户的实际网格，未运行 MATLAB 测试或电磁计算算例。日后需要复核合成测试时，可将项目 `tests` 目录加入 MATLAB 路径并运行 `test_GMP_export_nas_frames`；测试文件保留在 `output/nas_frames_validation` 的独立临时子目录。
