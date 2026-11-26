#!/bin/bash
# 临时探针实例：只为截图验证「⑧ 在线计算」页，不影响生产（3839）。
# 幂等：重复执行不会重建目录、不会重复起端口。
set -u

D=/tmp/syri_test2
PORT=3840

# 清掉可能残留的旧探针进程（只认 /tmp/syri_test2 与 /tmp/syri_test 的工作目录）
ps -eo pid,cmd | grep -E "Rscript run_app.R" | grep -E "syri_test" | \
  awk '{print $1}' | xargs -r kill 2>/dev/null
sleep 2

if [ ! -d "$D" ]; then
  cp -r /home/share/syri_suite "$D"
  sed -i 's/id = "pg_nav",/id = "pg_nav", selected = "pg_online",/' "$D/R/pg_module.R"
  echo "COPY_DONE"
else
  echo "DIR_EXISTS"
fi
grep -c 'selected = "pg_online"' "$D/R/pg_module.R"

cd "$D" || exit 1
setsid env GB_HOST=127.0.0.1 GB_PORT=$PORT GB_NO_BROWSER=1 \
  LANG=C.UTF-8 LC_ALL=C.UTF-8 \
  /usr/bin/Rscript run_app.R > /tmp/syri_test2.log 2>&1 &

sleep 22
if ss -lnt | grep -q ":$PORT"; then echo "LISTENING"; else echo "NOT_LISTENING"; fi
tail -4 /tmp/syri_test2.log
