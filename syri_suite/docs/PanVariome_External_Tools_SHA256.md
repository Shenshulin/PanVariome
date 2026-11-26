# 外部工具 SHA256 清单（阶段 J）

生成日期：2026-11-07
覆盖范围：`tools/windows/` 全部 156 个文件（145 个内容文件 + 完整清单本身）
机器可读版本：`tools/windows/SHA256SUMS.txt`（格式 `<sha256>  <相对路径>  <字节数>`）

校验方法：

```bat
cd /d <PanVariome 目录>
:: 逐行核对（PowerShell）
powershell -Command "Get-Content tools\windows\SHA256SUMS.txt | ForEach-Object { $p=$_.Split('  '); $h=(Get-FileHash $p[1] -Algorithm SHA256).Hash.ToLower(); if ($h -ne $p[0]) { 'MISMATCH: ' + $p[1] } }; 'done'"
```

---

## 1. HMMER 3.4（9 个可执行）

从官方 `hmmer.tar.gz`（SHA256 `ca70d94fd0cf271bd7063423aabb116d42de533117343a9b27a65c17ff06fbf3`）
+ 3 个补丁，用 Rtools45 GCC 14.3.0 静态编译。构建材料见 `tools/windows/hmmer/build/`。

| 文件 | 字节 | SHA256 |
|------|------|--------|
| `hmmbuild.exe` | 1 225 307 | `a0d613e43c7e4b773b66fee3915aa3d4c7a8c021a0692ff9444c063c52f35c21` |
| `hmmsearch.exe` | 1 261 544 | `f8eff850a5e9f16e5a81a54941eff30886e65cdf103fa3e23a0ab41a7623ae2f` |
| `hmmpress.exe` | 688 070 | `17e0d5cd8666bfc140339247b79469f9c457b580c8314092a3143e846c580e28` |
| `hmmstat.exe` | 669 872 | `edb65ca0e08472e91e52ecc3ae1051ccd721ee6204504f4f2c5114fa99f08d90` |
| `hmmfetch.exe` | 678 507 | `95531e9748b518cc8501adbe793a37e18ba3e2d78dfac196407fff397e63441e` |
| `hmmscan.exe` | 1 259 496 | `b8662ffa7dd4bb98f56cb7acb0e1ea2d5b35fb70631c34fea19986a8c02aa1f1` |
| `hmmalign.exe` | 1 097 202 | `d53b056ef86a3e910c3198a7280570fe7543a90989b15d465ebdbdf0b92c7d9d` |
| `hmmconvert.exe` | 675 353 | `20e27ae2f5032b161704248e5b0f351bcca8c69069560a842cce35e28802ee4e` |
| `hmmemit.exe` | 1 097 714 | `81cd31d6208602daef5a45f4a3f29628ce0d1576574004ee29e932bbb356f8ea` |

业务必需 5 个：`hmmbuild` / `hmmsearch` / `hmmpress` / `hmmstat` / `hmmfetch`；
另 4 个为备用（`hmmscan` / `hmmalign` / `hmmconvert` / `hmmemit`）。

HMMER 元数据文件：

| 文件 | 字节 | SHA256 |
|------|------|--------|
| `hmmer/VERSION.txt` | 756 | `9b702983e288f4ac8ecc0ecd9cb4e717723849f98a05e53baf83fa00a7f7a32f` |
| `hmmer/BUILD_INFO.txt` | 3 726 | `4eeaf0cf6308bd9165217e3d21b5234a2e9c067e6d240f572a0bd0d7a8a47bdf` |

---

## 2. MAFFT 7.526（官方 Windows 包，零修改）

| 文件 | 字节 | SHA256 |
|------|------|--------|
| `mafft/mafft.bat` | 939 | `705d28f1143ced805c2de187911c68a3ec409434cb6a4c07a80d95419dc27819` |
| `mafft/usr/bin/bash.exe` | 4 263 584 | `445c385f0c21b2d9cdf163388a19cd4d3465534b03bccc917b0523191dd46930` |
| `mafft/usr/bin/pv_mafft` | 1 858 | `0d125b287678271e57e583c5f68a588e324cb75ac58470e4ba1693bf9ebc8f16` |
| `mafft/usr/bin/msys-2.0.dll` | 3 301 064 | `19860cfb0ecf54ff7dc9416ca879d01354abd0067ea91856a8fca752ff7b9316` |

`pv_mafft` 是**本项目新增**的入口脚本（不是官方文件），用 `env -i` 起干净环境再 exec
官方脚本，避免继承调用方的环境变量。官方 `usr/bin/mafft` 原样保留、零修改。

其余 MAFFT 文件（`usr/lib/mafft/*.exe` 共几十个算法程序、`usr/bin/*.exe` 若干 MSYS 工具）
的逐个哈希在 `tools/windows/SHA256SUMS.txt` 里，不在此重复。

---

## 3. MAFFT 随附的 11 个 MSYS 运行库

必须随包，否则 MAFFT 起不来。逐个哈希见 `SHA256SUMS.txt` 中 `mafft/usr/bin/msys-*.dll`
的行；许可证与版本证据见 `docs/PanVariome_Third_Party_Licenses.md` §3.2。

```
msys-2.0.dll          msys-gcc_s-seh-1.dll   msys-gmp-10.dll
msys-mpfr-4.dll       msys-iconv-2.dll       msys-intl-8.dll
msys-z.dll            msys-readline6.dll     msys-pcre-1.dll
msys-ncursesw6.dll    msys-magic-1.dll
```

---

## 4. 其他随包可执行

| 文件 | 字节 | SHA256 | 说明 |
|------|------|--------|------|
| `bin/diamond.exe` | 8 504 832 | `c8bd6efa915af1a09b13c7de53aec6b75e96196da6df0509646d8f83e9605eb1` | DIAMOND 2.2.8，仅用于全对全同源群模式；获取记录缺失（见许可证报告 L3） |

---

## 5. 清单自身的完整性

`tools/windows/SHA256SUMS.txt` 覆盖除自身以外的**每一个**文件（156 − 1 = 155 行）。
发布目录里另有一份**全目录**清单 `SHA256SUMS.txt`（在发布根，覆盖包括本文档在内的
所有文件），见 `docs/PanVariome_Release_Checklist.md` F5。
