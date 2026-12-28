# 3d-print-design · Codex 项目技能

将本目录放在项目的 .agents/skills/3d-print-design 下。完整项目已按此布局打包。在项目根目录启动 Codex 以便扫描项目技能。当前会话可直接调用脚本，无需 Claude 连接器。基准案例保留自 [ClaudeCode #5](https://github.com/YuhaoWang-crypto/ClaudeCode/pull/5)，提交 bbbb67788f7b046d175c48b8435d326e759d4bea。reference 中的 Claude 文件只作为输入和对照。

建议 Linux、Python 3.12、Node 24。使用空目录或备份已有同名输出。[仓库示例](../../../examples/desk-headphone-hook/README.md) 提供完整运行命令。单独安装本技能时，在项目根目录运行以下命令。

```bash
python -m venv .venv
source .venv/bin/activate
S=.agents/skills/3d-print-design
python -m pip install -r "$S/requirements.txt"
npm install three@0.180.0 esbuild@0.25.10
export OPENBLAS_NUM_THREADS=1
python "$S/scripts/model.py"
python "$S/scripts/fea.py"
python "$S/scripts/report.py"
```

模型源代码按原图重建标称值，未实现通用 Partdown 解释器。设计修改需重新定位接触边界、载荷、试件和基准数据。report.py 内的参考节点仅对原设计有效。不要将测试示例的边界条件照搬到不同零件。3MF、STL 以毫米侧放，STEP 以设计姿态保存。demo.html 可离线打开，交互模型需要 WebGL 2。公开分发前核对原示例和依赖许可。
