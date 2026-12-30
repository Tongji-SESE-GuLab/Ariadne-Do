# Ariadne Do MCP

服务由调用方按需启动。传输使用 stdio，每行一条 JSON-RPC 消息。`stdout` 只传协议消息。可用 `2025-11-25`、`2025-06-18`、`2025-03-26`、`2024-11-05` 协议版本。

## 启动参数

| 参数 | 行为 |
|---|---|
| `mcp --root /absolute/project` | 使用指定工作目录，只读，展示完整可用工具 |
| `--agent` | 精简工具列表，使用 `ariadne_discover` 查参数和 `ariadne_workflow` 串联操作 |
| `--allow-write` | 允许在工作目录下生成文件和新任务目录 |
| `--allow-external` | 允许需要本机外部程序的计算、PLATON 引擎和 PDF 渲染 |
| `--prewarm-cuda` | Linux CUDA 构建启动时初始化设备，供常驻会话复用 |

[只读模板](integrations/mcp/readonly.json) 与 [可写模板](integrations/mcp/workbench.json) 使用绝对路径占位符。安装包只提供模板。启用全部工具时无需 `--agent`。MCP 不注册 `official`、`platon` 透传或 TUI。

## 调用示例

以下是 `tools/call` 的 `params`。假设工作目录下有 `model.cif`、`overlap.hkl`。公开示例见 [Ni 双晶](examples/hklf5/README.md)。

```json
{"name":"ariadne_inspect","arguments":{"path":"model.cif","hkl":"overlap.hkl","hklf":5,"same_phase":true}}
```

先读 `reports[0].data.decision` 中的 `status` 与缺项。对已确认同相的样品，可将两个晶畴与同一结构联合精修。写出任务需要 `--allow-write`，`out_dir` 使用新目录名。

```json
{"name":"ariadne_refine","arguments":{"path":"model.cif","hkl":"overlap.hkl","hklf":5,"same_phase":true,"refine_fractions":true,"domain_fractions":"0.58962,0.41038","joint_backend":"auto","out_dir":"fit-01"}}
```

从 `fit-01/agent.json` 或返回的 `decision` 读取收敛状态、秩、晶畴分数、标准不确定度、R1、GooF 和复查项目。重启后通过任务目录直接取证。

```json
{"name":"ariadne_evidence","arguments":{"path":"fit-01","topic":"observations","group":813}}
```

```json
{"name":"ariadne_evidence","arguments":{"path":"fit-01","topic":"covariance","parameters":"Ni1.x,Ni1.y"}}
```

```json
{"name":"ariadne_evidence","arguments":{"path":"fit-01","topic":"review","limit":5}}
```

普通结构检查和告警编号检索如下。`ariadne_catalog` 可在完整工具列表中直接调用，精简模式通过工作流调用。

```json
{"name":"ariadne_check","arguments":{"path":"model.cif","mode":"experiment","rules":"scientific","deep":true,"limit":5}}
```

```json
{"name":"ariadne_workflow","arguments":{"steps":[{"id":"lookup","tool":"ariadne_catalog","arguments":{"code":"PLAT232_ALERT_2_B"}}]}}
```

通过 `ariadne_discover` 获取当前构建与权限下的参数定义。大结果使用返回的 `result_id` 分页。页偏移从 0 开始，告警序号与观测组号从 1 开始。会话中的缓存 ID 是临时引用，跨进程请使用保存的目录或报告。

```json
{"name":"ariadne_discover","arguments":{"tool":"geometry"}}
```

```json
{"name":"ariadne_result","arguments":{"result_id":"<returned id>","section":"findings","offset":0,"limit":10}}
```

## 工作流与报告

[workflow.json](examples/hklf5/workflow.json) 演示检查输入、条件精修、查重叠组与协方差、复查 A/B 级告警。[weights.json](examples/hklf5/weights.json) 比较同一反射分组上的权重选择。CLI 和 MCP 共用配方格式。

```sh
A="$HOME/CrystallographyPrograms/ariadne-do"
cp -R "$A/examples/hklf5" ./ni-case
ariadne-do workflow ./ni-case/workflow.json --root ./ni-case --allow-write --pretty
```

单个工作流最多 16 步，`bindings` 可以将已生成的文件名和结果 ID 传给下一步。检查 `execution.outcome` 的 `completed`、`blocked`、`failed`，并查看各步状态。数值收敛、告警和反射族比较分别解读。遇到 `selection_uncertain` 时保留候选及独立数据，查看差异主要来自哪些反射族。

报告导入时保留原始 `source`、`signature`、`line`、`object` 和重复项。`--engine checkcif --reference` 将原报告放在主告警列表，将独立重算存入 `native_findings`。填写 VRF 时用实际实验记录、修订或计算依据。
