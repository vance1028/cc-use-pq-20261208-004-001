# 惰性示踪管线交接复核

这是一个离线水力试验回放工具。在已给定体积流量的合成管网中追踪惰性示踪物，无需压力求解。交接人员可以核对出口交付的体积、示踪质量和流量加权化验值，也能沿管存、节点来去流及不在交付窗口的出流查账。样本是人工构造的台架工况。

## 构建与运行

Linux、C++17、CMake 和 Make。ASan 检查使用 Clang。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
build/tracer-handoff fixtures/handoff.plan --check
build/tracer-handoff fixtures/handoff.plan handoff-output
```

调蓄筒工况（先充存旧液、停供留存、再反向交付）：

```sh
build/tracer-handoff fixtures/tank.plan --check
build/tracer-handoff fixtures/tank.plan tank-output
python3 -I tools/tank_reference.py --check tank-output
```

`fixtures/tank.plan` 中 `far` 节点的筒容量 30 L、初始 5 L 浓度 8 mg/L；留存阶段新料 2 mg/L 充入使筒内升至 7 L，停供阶段保持，反向交付 1.5 L 后筒内降至 5.5 L，换向侧 `near_draw` 的凭证化验值由筒内旧液与管段驻留共同决定。把容量改到 6.5 L（留存末体积 7 L）或把反向阶段延长到 6 s（筒会抽空）时，命令以非零状态拒绝且不产生输出目录。

`--check` 只核对计划并显示各阶段时间上限、流向和窗口的期望体积。完整运行要求目标目录不存在且其父目录存在。输出发布在所有 CSV 写完后进行。若进程强制中止留下 `.incomplete` 目录，确认无写入者后可选新输出位置继续，或移开遗留目录。已有结果不会被覆盖。

## 计划文本

记录按空白分隔，支持 `#` 注释。标识符限 48 个 ASCII 字母、数字、下划线或连字符。名称区分大小写。引用使用先声明的标识符。时间为整数微秒，管段流量为有符号 mL/s，终端流量为非负 mL/s；浓度用 mg/L。

| 记录 | 后续字段 |
|---|---|
| `tracer-plan` | 版本 1 |
| `step` | 最大请求时间步 |
| `node` | 节点名 |
| `tank` | 节点名、容量（升）、初始液体量（升）、初始浓度（mg/L） |
| `pipe` | 管名、名义上游、名义下游、单元数、米、升、初浓度 |
| `seed` | 已声明管名、首单元索引、排他末索引、初浓度。可多次声明相邻但不重叠区间 |
| `supply`、`outlet` | 终端名、节点名。终端类型固定 |
| `period` | 阶段名、持续时间 |
| `flow` | 管名、流量。负流量交换管的进出端，零为停流 |
| `terminal` | 终端名、流量。供料终端再给一个浓度 |
| `end` | 阶段结束 |
| `window` | 凭证名、出口名、开始时间、排他结束时间、最低交付升数、最高 mg/L |

`tank` 把一个已声明节点变成带有限容量的完全混合调蓄筒：容量必须为正，初始液体量不得超过容量，初始浓度在允许范围内。也接受带筒名的形式 `tank 筒名 节点名 容量 初始量 初浓度`（筒名遵守同一标识符规则），以及 `node 节点名 容量 初始量 初浓度` 的扩展写法；`reservoir`、`vessel`、`buffer` 等同义关键字和“任意关键字 + 筒形状字段”的写法同样可解析。同一节点至多一个筒。

在第一个阶段或窗口前完成几何声明。每阶段完整声明各管段和终端的流量。未声明 `tank` 的节点仍视为零容积、瞬时混合点，每阶段流入与流出体积必须相等，否则拒绝计划。调蓄筒节点允许净积累或净取用：筒体积在阶段内随各实际管路和终端流量线性变化，编译时逐阶段传播起末体积，一旦会在阶段内抽空（体积为负）或超过容量，计划在读取/`--check`/运行阶段即被拒绝，且不会创建输出目录；恰好在阶段端点排空或恰好装满允许。筒浓度是有记忆的完全混合状态，所有从该节点出发的管路和出料终端都取筒内当前浓度，进入筒的管路仍使用其出口单元浓度。时间步除管段 CFL 外还受筒内周转尺度限制。反转时管段索引继续从名义上游计，驻留浓度也不重排。同一出口的窗口不能重叠，窗口可以跨阶段，多个出口的窗口互相独立。单元数上限为 262,144，最长 7 天，并受 3 亿单元步预算约束。默认正性步长限制和事件切割可使实际步长小于请求值。

## 交付记录

- `receipts.csv` 保存窗口累计体积与示踪物质量。化验值为累计质量除以累计体积，零体积的化验值留空。先判定零交付，再判定体积不足，最后按上限判定浓度，等于上下限允许。
- `inventory.csv` 记录每阶段每管段的起末库存、真实流向、进入及离开质量和残差。
- `tanks.csv` 记录每阶段每调蓄筒的容量、起末体积与示踪质量，以及按该阶段真实进出管路和终端归集的进出体积/质量与残差；筒内留存与 `inventory.csv` 的管内留存、`receipts.csv`/`terminals.csv` 的出料分别对账。无筒计划也会写出仅含表头的该文件。
- `terminals.csv` 记录供料和出料的总量。出口另拆分窗口内与窗口外。
- `junctions.csv` 以每个节点为单位复核管段流入流出与外部供取料；调蓄筒节点的体积/质量差额由 `tanks.csv` 的筒库存变化承接，两端的库存区别归属于管段。
- `field.csv` 记录最终浓度，距离从管段名义上游量起，以单元中心表示。

对流求解采用有限体积法、限幅重构及二级时间积分；调蓄筒与管段使用同一套二级时间推进和梯形通量核算，筒库存变化与台账归集的同一通量严格对应。交付和库存用求解实际消耗的同一通量核算。在管段边界使用边界单元值，网络全域精度会受混合、流向跳变和限幅影响。已有测试使用解析指数曲线、平移脉冲参考和混合节点的独立计算，验证网格加密、时间加密、非负有界性和守恒；`tests/tanks.cpp` 另用独立的细步 RK4 完全混合参考核对筒浓度与出口化验值的误差和加密收敛，并覆盖先留存再反向交付、筒库存对账以及抽空/超容量拒绝。`tools/tank_reference.py` 是不依赖 C++ 实现的同一参考，可对输出目录执行 `python3 -I tools/tank_reference.py --check <输出目录>`。

## 资源与检查

```sh
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++ -DHANDOFF_ASAN=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ctest --test-dir build-asan -V
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DRELEASE="$PWD/build/tracer-handoff" -DASAN="$PWD/build-asan/tracer-handoff" \
  -DINPUT="$PWD/fixtures/resources.plan" -DOUTPUT="$PWD/resource-output" -P tools/acceptance.cmake
```

最后一项对同一大型夹具跑方向反转和终端边界。普通构建按 Linux 的 VmHWM 测整进程峰值，预算 80 MiB。ASan 版本独立运行边界工况。受容器限制只关闭 LeakSanitizer。
