# -*- mode: python ; coding: utf-8 -*-


a = Analysis(
    ['flet_entry.py'],
    pathex=['D:\\syri\\PanVariome_Python\\src'],
    binaries=[],
    datas=[('D:\\syri\\PanVariome_Python\\external_tools', 'external_tools')],
    hiddenimports=[
        'panvariome.flet_app.app',
        'matplotlib.backends.backend_svg',
        'matplotlib.backends.backend_pdf',
        'matplotlib.backends.backend_agg',
    ],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=['PySide6', 'shiboken6'],
    noarchive=False,
    optimize=0,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='PanVariomeFlet',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    version='D:\\syri\\PanVariome_Python\\build\\fletpack49_tmp\\5b45342e-e914-4272-ab95-98f69c8feb92',
)
coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='PanVariomeFlet',
)
