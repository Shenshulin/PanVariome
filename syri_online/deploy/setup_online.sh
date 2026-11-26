#!/usr/bin/env bash
# =============================================================================
#  setup_online.sh  --  在服务器上落地 PanVariome Online（幂等，可重复执行）
#
#  ⚠ 本文件必须是 **LF** 行尾。Windows 下用编辑器改过、或用 Python 以文本模式
#     写回，都会悄悄变成 CRLF；在 Linux 上执行时第 8 行就报
#     `set: pipefail: invalid option name` 然后退出（2026-11-03 踩过一次）。
#     检查：grep -c $'\r' setup_online.sh   → 必须是 0
#
#  前置：/tmp/syri_online.tar.gz 与 /tmp/gene_browser.db 已 scp 上传
#  影响：新增 systemd 单元 syri-online（端口 3840），**不动** 现有 syri-suite
# =============================================================================
set -euo pipefail

APP=/home/share/syri_online
SRC_TAR=/tmp/syri_online.tar.gz
SRC_DB=/tmp/gene_browser.db
SRC_RDS=/tmp/gene_browser.len_by_file.rds

say() { printf '\n=== %s ===\n' "$*"; }

say "1/6 停止旧实例（若在跑）"
systemctl stop syri-online 2>/dev/null || true

say "2/6 解包代码到 $APP"
[ -f "$SRC_TAR" ] || { echo "缺少 $SRC_TAR"; exit 1; }
mkdir -p /home/share
# 解到 /home/share 会生成 /home/share/syri_online；先清掉旧的代码文件但保留 db/ 与 logs/
if [ -d "$APP" ]; then
  find "$APP" -mindepth 1 -maxdepth 1 ! -name db ! -name logs -exec rm -rf {} +
else
  mkdir -p "$APP"
fi
tar xzf "$SRC_TAR" -C /home/share
mkdir -p "$APP/logs" "$APP/db"

say "3/6 落数据库"
for f in "$SRC_DB" "$SRC_RDS"; do
  [ -f "$f" ] || { echo "缺少 $f"; exit 1; }
  cp -f "$f" "$APP/db/"
done
chmod 644 "$APP"/db/*
ls -lh "$APP/db/"

say "4/6 安装 systemd 单元"
install -m 644 "$APP/deploy/syri-online.service" /etc/systemd/system/syri-online.service
systemctl daemon-reload
systemctl enable syri-online >/dev/null 2>&1 || true

say "5/6 启动"
systemctl restart syri-online

say "6/6 等待就绪（最多 60 s）"
ok=0
for i in $(seq 1 30); do
  code=$(curl -s -o /dev/null -w '%{http_code}' --noproxy '*' --max-time 3 \
         http://127.0.0.1:3840/ 2>/dev/null || echo 000)
  if [ "$code" = "200" ]; then ok=1; echo "本地 3840 已就绪（第 ${i} 次探测，HTTP $code）"; break; fi
  sleep 2
done
if [ "$ok" != "1" ]; then
  echo "!! 服务没起来，最近 40 行日志："
  tail -40 "$APP/logs/app.log" 2>/dev/null || journalctl -u syri-online -n 40 --no-pager
  exit 1
fi

systemctl is-active syri-online
echo "--- 内存占用 ---"
systemctl show syri-online -p MemoryCurrent -p MemoryMax
echo "--- syri-suite 未受影响 ---"
systemctl is-active syri-suite
echo "完成。"
