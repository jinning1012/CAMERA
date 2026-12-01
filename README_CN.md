# CAMERA 3.0.1

主要函数：run_camera、camera_marker、camera_cluster；保留兼容函数 camera。
安装步骤和四方法调用说明见 README.md 与 inst/USAGE.md。

本次保留 109 个计算必需的 reference/mapping，约 99 MB。历史构建快照、
旧备份和仅用于溯源检查的外部文件不再随运行包分发。
reference 使用稳定名称，不再要求预先固定的文件/组件校验码；仍检查模型
结构、基因和标签顺序、投影及 mapping 的数学兼容性。观测校验码仅记录到结果。
更新方式见 REFERENCE_UPDATES.md。包内运行限制不因网站单独调整而改变。
公开再分发范围仍需遵循 inst/r/REDISTRIBUTION_NOTICE.md。
