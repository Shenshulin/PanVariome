"""GUI 视觉主题（浅色）。

为什么不用 qdarktheme 之类的第三方主题包：本项目要打包成单文件 exe 交付给
非程序员用户，少一个依赖就少一处打包坑。QSS 全部内联，零外部资源。
"""

from __future__ import annotations

#: 主色（按钮、选中项、进度条）
ACCENT = "#2563eb"
ACCENT_HOVER = "#1d4ed8"
ACCENT_LIGHT = "#eff6ff"

#: 语义色
OK = "#16a34a"
WARN = "#d97706"
FAIL = "#dc2626"

#: 中性色
TEXT = "#1f2937"
TEXT_MUTED = "#6b7280"
BORDER = "#e5e7eb"
BG = "#f5f6f8"
CARD = "#ffffff"


QSS = f"""
QWidget {{
    background: {BG};
    color: {TEXT};
    font-family: "Microsoft YaHei UI", "Microsoft YaHei", "Segoe UI", sans-serif;
    font-size: 13px;
}}

/* ---- 侧边栏 ---- */
#Sidebar {{
    background: {CARD};
    border-right: 1px solid {BORDER};
}}
#Brand {{
    padding: 18px 16px 6px 18px;
    font-size: 16px;
    font-weight: 600;
    color: {TEXT};
}}
#BrandSub {{
    padding: 0 16px 14px 18px;
    font-size: 11px;
    color: {TEXT_MUTED};
}}
#Nav {{
    background: transparent;
    border: none;
    outline: none;
}}
#Nav::item {{
    padding: 10px 14px;
    margin: 2px 8px;
    border-radius: 8px;
    color: {TEXT};
}}
#Nav::item:hover {{
    background: {ACCENT_LIGHT};
}}
#Nav::item:selected {{
    background: {ACCENT};
    color: #ffffff;
    font-weight: 600;
}}

/* ---- 卡片 ---- */
#Card {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 10px;
}}
#CardTitle {{
    font-size: 14px;
    font-weight: 600;
    color: {TEXT};
}}
#CardHint {{
    font-size: 12px;
    color: {TEXT_MUTED};
}}
#PageTitle {{
    font-size: 20px;
    font-weight: 600;
}}
#PageSub {{
    font-size: 12px;
    color: {TEXT_MUTED};
}}

/* ---- 顶层入口（同源鉴定：主入口 · 证据 / 公共工作流） ---- */
/* 内层工作流页签仍用系统默认样式，只把最外层做成「一级切换」的观感 */
#EntryTabBar {{
    background: transparent;
}}
#EntryTabBar::tab {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    padding: 7px 16px;
    margin-right: 8px;
    color: {TEXT_MUTED};
}}
#EntryTabBar::tab:hover {{
    color: {TEXT};
    border-color: #cbd5e1;
}}
#EntryTabBar::tab:selected {{
    background: {ACCENT_LIGHT};
    border-color: {ACCENT};
    color: {ACCENT};
    font-weight: 600;
}}

/* ---- 控件 ---- */
QPushButton {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    padding: 7px 14px;
    min-height: 18px;
    color: {TEXT};
}}
QPushButton:hover {{
    border-color: #cbd5e1;
    background: #fafafa;
}}
QPushButton:disabled {{
    color: #b6bcc5;
    background: #f3f4f6;
}}
QPushButton#Primary {{
    background: {ACCENT};
    border: 1px solid {ACCENT};
    color: #ffffff;
    font-weight: 600;
}}
QPushButton#Primary:hover {{
    background: {ACCENT_HOVER};
}}
QPushButton#Primary:disabled {{
    background: #9ab6f5;
    border-color: #9ab6f5;
    color: #ffffff;
}}

QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    padding: 6px 8px;
    min-height: 18px;
    selection-background-color: {ACCENT};
}}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus {{
    border-color: {ACCENT};
}}
QLineEdit[readOnly="true"] {{
    color: {TEXT_MUTED};
    background: #fafafa;
}}

QProgressBar {{
    border: none;
    border-radius: 4px;
    background: #e8eaee;
    height: 8px;
    text-align: center;
}}
QProgressBar::chunk {{
    background: {ACCENT};
    border-radius: 4px;
}}

QTableWidget {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    gridline-color: #f0f1f3;
    selection-background-color: {ACCENT_LIGHT};
    selection-color: {TEXT};
}}
QHeaderView::section {{
    background: #fafbfc;
    border: none;
    border-bottom: 1px solid {BORDER};
    padding: 6px 8px;
    font-weight: 600;
    color: {TEXT_MUTED};
}}

QPlainTextEdit {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    padding: 6px 8px;
    selection-background-color: {ACCENT};
}}
QPlainTextEdit:focus {{
    border-color: {ACCENT};
}}
/* 日志坞：唯一需要深色等宽的地方，按 id 上样式，别波及输入框 */
#LogPanel {{
    background: #0f172a;
    color: #d7e0ea;
    border: 1px solid {BORDER};
    border-radius: 8px;
    font-family: "Cascadia Mono", "Consolas", monospace;
    font-size: 12px;
}}

/* 卡片里的说明文字不该有底色：全局 QWidget 规则会刷成页面灰，卡上就成了灰条 */
QLabel {{
    background: transparent;
}}
#ChipHolder {{
    background: transparent;
}}

QScrollArea {{
    background: transparent;
    border: none;
}}

QStatusBar {{
    background: {CARD};
    border-top: 1px solid {BORDER};
    color: {TEXT_MUTED};
}}

QCheckBox {{
    spacing: 6px;
}}

/* Protein QC：统计卡片 / 过滤器 / 图表区 */
#ProteinQCStatCard {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    padding: 4px 6px 8px 6px;
    font-size: 12px;
    color: {TEXT_MUTED};
}}
#ProteinQCStatValue {{
    font-size: 22px;
    font-weight: 700;
    color: {ACCENT};
    padding: 4px 0;
}}
#ProteinQCFilterBox {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
    margin-top: 2px;
}}
#b1ProteinCountView, #b1ProteinLengthView {{
    background: {CARD};
    border: 1px solid {BORDER};
    border-radius: 8px;
}}
#QcChartSection, #QcStatsSection {{
    background: transparent;
    border: none;
}}
#QcSectionTitle {{
    font-size: 13px;
    font-weight: 600;
    color: {TEXT};
    padding: 2px 0;
}}
"""
