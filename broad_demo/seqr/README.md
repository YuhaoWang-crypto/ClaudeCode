# seqr 本地 demo 步骤（无 Broad 权限、不下载 GB 级参考库）

1. 起 `postgres:16` 和 `gcr.io/seqr-project/seqr-clickhouse:26.3.9`，同一 docker network，postgres 主机名须为 `postgres`；ClickHouse 用户/设置/named collection 按 seqr 的 `.github/workflows/unit-tests.yml` 配。
   在带 TLS 代理的环境，要把 CA 配进 ClickHouse 的 `openSSL.client.caConfig`，否则迁移会静默重试几百次，看起来像卡死。
2. 建 postgres 库 `seqrdb`、`reference_data_db`，以及 ClickHouse 库 `seqr`。
3. Python 3.11 装 `requirements.txt` + `requirements-dev.txt`；前端用 Node 14 执行 `npm ci` 和 `node scripts/build.js`。
4. `python stub_runner.py &`：代替 pipeline-runner 应答 6000 端口（迁移最后会通知它拉参考库；真实部署请用官方 runner）。
5. 环境变量：`CLICKHOUSE_READER_USER=clickhouse_read_only CLICKHOUSE_WRITER_USER=clickhouse_test CLICKHOUSE_SERVICE_HOSTNAME=localhost PIPELINE_RUNNER_HOSTNAME=localhost`
6. `manage.py migrate`，再分别加 `--database=reference_data`、`--database=clickhouse_write`。
7. `manage.py shell < demo_load.py`：载入仓库自带的 1kg 示例项目，并给测试账号设一个仅限本地的密码。
8. `manage.py collectstatic --no-input`、`manage.py runserver`，然后 `python search_demo.py`。

注意：单测库和正式库共用同一个 RocksDB 路径，**不要在同一 ClickHouse 实例上既跑单测又跑服务**；迁移中途失败后也要换空数据目录重来。跑后端单测前不要构建 `ui/dist`，否则 2 个页面测试会失败。

**重启 ClickHouse 前注意**：实例重启后，刷新型物化视图会自动开始下载全量 gnomAD/TopMed/SpliceAI 等（实测几分钟内占 9 GB 内存、几十 GB 磁盘）。demo 用完即删，不要 `docker restart`；真要全量数据请备足磁盘。
