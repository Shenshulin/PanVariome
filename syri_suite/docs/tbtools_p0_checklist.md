# TBtools 插件 · P0 验证包

> 对应 `docs/tbtools_plugin_plan.md` §6 的五项假设。
> 本包**不含任何业务代码**，只有一个 Hello-Shiny 页面，目的是把不确定性先打掉。

---

## 一、已经做好的东西

| 位置 | 内容 |
|---|---|
| `tbtools/probe/` | 插件源目录（`GUI.config.txt` + `Plugin_BinaryPluginMaker.jar` + `bin/`） |
| `C:\Users\Shenshulin\.TBtools\.Plugin\SYRI_Probe\` | **已装好**，打开 TBtools 应能在 Plugin 菜单里看到 `SYRI_Probe` |
| `dist/tbtools_probe_20261102.zip`（63 KB） | 可分发形态，`Others > Install Plugin` 可直接装 |
| `scripts/build_tbtools_probe.py` | 生成 / 安装 / 打包一条命令 |

插件界面只有 4 个参数：工作目录、端口、是否开浏览器、**启动模式（bg/fg）**。
点 Start 后会写一份 `probe_report.txt` 到工作目录，并把结论直接打在输出里。

---

## 二、我已在本地验证过的（附证据）

| 项 | 结果 | 证据 |
|---|---|---|
| 启动器秒级返回 | ✅ 3.0 s | 计时：3 042 ms，含 15 s 内的轮询提前退出 |
| 启动器退出码 | ✅ 0 | `launcher exit code: 0` |
| 服务真的起来 | ✅ | `Listening on http://127.0.0.1:7813`；`curl` 返回 **HTTP 200**，页面标题 `TBtools plugin probe - PASS if you can read this` |
| 端口被占用时自动顺延 | ✅ | 传 7800（被现有实例占用）→ 报告 `7800 (taken, moved to 7801)` |
| 前台阻塞模式 | ✅ | `fg` 模式监听 7816，跨命令持续存活 |
| 后台分离模式 | ✅ | `bg` 模式监听 7815 |
| 从**安装后**的目录运行 | ✅ | 用 `.TBtools\Plugin\SYRI_Probe\bin\run_probe.bat` 跑通 |
| 参数传递 | ✅ | `arg[1..3]` 按元件顺序到达，与 MUMmer 插件的 `%1..%n` 规律一致 |

**没能验证的两项**（需要你或真机）：

- **P0-4：TBtools Rserver 的 R 版本** —— 本机 `.Plugin` 下没有 `Rserver` 目录，没装就无法读到那个 R 的版本。插件的 bat 已写成「优先 Rserver → 再 PATH → 再 Program Files」，你装完 Rserver 再点一次 Start，报告里的 `R version` 就是答案。
- **P0-1 的深层一半：启动器退出后服务是否还活着** —— 在我的执行环境里，命令一结束整棵进程树就被回收，所以这里测不出来；必须在 TBtools 里看（下面第 4 步）。

---

## 三、你要做的 5 步

### 第 1 步：确认插件出现在菜单里（P0：config 是否被正确解析）

打开 TBtools → 菜单 `Others > Plugin` → 找 `SYRI_Probe`。

- ✅ 看到 → `GUI.config.txt` 的格式、编码、分隔符都对。
- ❌ 没看到 → 把 `C:\Users\Shenshulin\.TBtools\.Plugin\SYRI_Probe\` 整个删掉，告诉我现象，我改格式。

### 第 2 步：点开，看界面（P0：元件渲染）

应当看到 1 行标题 + 4 个文本框，默认值分别是 `.`、`7800`、`1`、`bg`。

- ✅ 4 个框都在 → 元件类型与坐标都正确。
- ⚠️ 少了框或错位 → 坐标列（StartX/EndX/StartY/EndY）要调。

### 第 3 步：点 Start（P0-1：是否立即返回）

第一次**保持 `bg`**，点 Start。

- ✅ **几秒内就出现输出**（`RESULT: P0-1 PASS`），TBtools 可以再点第二次 → 后台模式可用，正是方案想要的。
- ⚠️ 一直转圈不返回 → 说明 TBtools 在等命令结束，bg 模式它不认，请直接做第 4 步。

### 第 4 步：关掉插件窗口后，服务还在吗（P0-1 的深层那一半）

第 3 步之后：

1. 记下报告里的端口（默认 7800）；
2. **关掉插件的窗口**；
3. 浏览器再打开 `http://127.0.0.1:7800`。

- ✅ 还能打开 → **服务独立存活**，后台方案成立，可以按计划做正式插件。
- ❌ 打不开（连接被拒）→ 说明服务跟着窗口一起没了。这时改用 `fg` 模式重做第 3–5 步：`fg` 会一直阻塞，TBtools 用 `RshinyAppClose` 按端口 `taskkill` 收尾（这个机制我在执行器 jar 里读到了）。

> 顺便看一眼：进程管理器里那个 `Rscript.exe` 在关窗后消失了没有。消失就说明 TBtools 会清理，`fg` 模式是安全的。

### 第 5 步：装 Rserver 再跑一次（P0-4）

如果方便，从 Plugin Store 装 `Rserver`，再点一次 Start。报告里的：

```
R version       : ...
.libPaths()     : ...
shiny available : YES / NO
```

就是 TBtools 自带的那个 R 的真实情况。**这决定正式插件走「自带运行时」还是「复用 Rserver」**——如果它是 4.1 以上且 `shiny` 有，方案 B 才有资格上桌。

---

## 四、本地已经踩到、正式插件一定会复用的 5 个坑

这几条是这次真跑出来的，不是猜的，直接决定正式插件的写法：

1. **`writeLines()` 没有 `append` 参数**。写成 `writeLines(x, f, append = TRUE)` 会报 `unused argument`，而外面套了 `tryCatch` 就变成**静默不写文件**——排查了半小时。要用 `cat(x, file = f, append = TRUE)`。
2. **子进程持有 stdout 文件时，父进程读同一个文件必定 `Permission denied`**（Windows 文件锁）。所以状态用**独立小文件**写，不要用日志重定向。
3. **R 的 `serverSocket()` 在 Windows 上会误判端口空闲**（SO_REUSEADDR 允许重复绑定）。判断端口占用必须用 **TCP connect**。
4. **R 4.6.0 + rlang：进程一退出就段错误（`0xC0000005` / 退出码 -1073741819）**。启动器只要 `requireNamespace("shiny")` 就会把 rlang 拉进来，于是退出码变成非 0 → **TBtools 会把「成功启动」显示成失败**。改用 `find.package()` 只查不加载。
5. **`system()` 不走 `cmd.exe`**，`start` 是 cmd 内置命令，必须用 `shell()`。

另外两条工程事实：

- **插件不需要注册表**：`~/.TBtools/TBtools.config` 里没有任何插件记录，TBtools 直接扫描 `.Plugin\<名字>\` 目录。所以可以手工装配、可以脚本化，不必每次都开 GUI 导出。
- **插件目录结构**（从已装的 MUMmer / Root a PhyloTree 两个插件逐字节抄的）：
  ```
  .Plugin\<名字>\
    GUI.config.txt          # 界面与命令定义
    Plugin_BinaryPluginMaker.jar   # 通用执行器，任何插件都带一份
    bin\                    # 可执行文件与依赖
    lib\                    # 空着即可（TBtools 主程序提供 classpath）
  ```
  `GUI.config.txt` 是 **tab 分隔、UTF-8、CRLF**，列顺序：
  `Num / Arg / Type / Desc / Def.Val / StartX / EndX / StartY / EndY`，
  首行 `#Exe` + tab + 可执行文件绝对路径。**`Arg = 0` 的元素（Note）不占命令行位置**，其余按顺序成为 `%1 %2 ...`。

---

## 五、怎么退回去

删掉一个目录即可，TBtools 下次启动就不再列出它：

```
rmdir /s /q "C:\Users\Shenshulin\.TBtools\.Plugin\SYRI_Probe"
```

不会动 TBtools 本体，也不会动你已装的 MUMmer / Root a PhyloTree。

---

## 六、跑完之后我要的四个答案

1. `SYRI_Probe` 在菜单里出现了吗？
2. `bg` 模式点 Start 是否几秒内返回？
3. 关窗后 `http://127.0.0.1:7800` 还能打开吗？（决定 bg / fg）
4. 装了 Rserver 的话，报告里的 `R version` 是多少？（决定运行时方案）

有这四个，正式插件的架构就不用再猜了。
