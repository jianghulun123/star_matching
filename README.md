# 星星识别 star_matching

手机星空照片 plate-solving + 命名星标注。拍一张星空，解算出视场中心、朝向和视场角，再把圈出的星或图里最亮的星对上星表里的名字（有中文名就显示中文名）。

## 快速开始

```bash
git clone https://github.com/jianghulun123/star_matching.git
cd star_matching
python3.12 -m venv .venv
.venv/bin/pip install -r scripts/requirements.txt
# 装 V6 求解轮子（见下面“为什么不用 PyPI 的 tetra3rs”）
.venv/bin/pip install --no-deps \
  https://github.com/jianghulun123/star_matching/releases/download/db-v6-mag10/tetra3rs-0.14.1+v6-cp312-cp312-linux_x86_64.whl

# 解一张 20° 视场的照片，圈出像素 (512, 384) 的星
.venv/bin/python scripts/match_image.py --image photo.jpg --fov-deg 20 \
  --cache-dir star_db --shared-catalog star_db/shared.bin \
  --target-x 512 --target-y 384 --out result.json

# 不知道视场多大时用自动梯子；列出图里最亮的 15 颗星
.venv/bin/python scripts/match_image.py --image photo.jpg --fov-deg 20 \
  --cache-dir star_db --shared-catalog star_db/shared.bin \
  --centroid-method auto --list-brightest 15 --out result.json
```

第一次运行时，缺的星库文件会自动从本仓库的 Release（`db-v6-mag10`）下载并校验
（大小 + sha256），存在 `--cache-dir` 里，以后直接复用。`--no-download` 可以关掉
下载，改成本地从 Gaia DR3 现建（每个视场段要几分钟）。

## 星库（Release `db-v6-mag10`）

| 文件 | 大小 | 用途 |
| --- | --- | --- |
| `shared_g10.bin` | 22 MB | 共享星表（482,176 颗星，G < 10） |
| `tetra3_g10_fov1.0-2.0.pattern.bin` | 627 MB | 1–2° 望远镜窄视场（分 6 个约 100 MB 的 `*.part0N` 文件上传，下载时自动合并校验） |
| `tetra3_g10_fov2.0-10.0.pattern.bin` | 259 MB | 2–10° 放大/裁剪照片（分 3 个约 100 MB 的 `*.part0N` 文件上传，下载时自动合并校验） |
| `tetra3_g10_fov10.0-45.0.pattern.bin` | 11 MB | 10–45° 密场 |
| `tetra3_g10_fov14.0-30.0.pattern.bin` | 5 MB | 14–30°（默认 Tetra3rs 阶段） |
| `tetra3_g10_fov50.0-80.0.pattern.bin` | 0.8 MB | 50–80° 手机超广角 |
| `tetra3rs-0.14.1+v6-cp312-cp312-linux_x86_64.whl` | 0.8 MB | V6 求解轮子（Python 3.12 / Linux x86_64） |

`data/star_db_manifest.json` 是下载清单：仓库、tag、下载地址、每个文件的
大小和 sha256。`--db-base-url` 可以改下载地址（比如本地镜像），
`--db-manifest` 可以换一份清单。`--dense-field` 用的 mag 11 没有发行版文件，
仍需本地现建。

也可以手动下载：把上面六个文件放到 `--cache-dir` 指向的目录，共享星表放到
`--shared-catalog` 指向的位置（`shared.bin` → `shared_g10.bin`）即可。
手动下载分片文件时，把同一文件的 part01、part02……按顺序拼起来
（`cat tetra3_g10_fov1.0-2.0.pattern.bin.part0* > tetra3_g10_fov1.0-2.0.pattern.bin`），
再对照清单校验 sha256。

## 为什么不用 PyPI 的 tetra3rs

星库是本地 fork 的 V6 格式：12 字节条目（只存 4 个星号）、差分编码 +
共享星表、按天区（HEALPix tile）分块。原版 tetra3rs 读不了 V6 文件，
所以要用 Release 里附的 V6 轮子。V6 轮子仍能读 V2–V5 的老库。
完整格式演进见 `references/tetra3-notes.md`。

## 目录

- `SKILL.md` — skill 说明：解算梯子、各视场段的用法、校验标准
- `scripts/match_image.py` — 照片解算 + 亮星列表（Tetra3rs）
- `scripts/query_gaia.py` — astroquery.gaia 锥形查询
- `scripts/build_name_table.py` — 从 HYG 星表构建本地星名表
- `scripts/annotate.py` — 给解算结果画圈加注
- `data/star_names.json` — 本地星名表（3,433 颗有名字/编号的星，64 颗有中文名）
- `data/star_db_manifest.json` — 星库下载清单
- `references/` — 各照片验证过的经验：密场、宽视场、放大、窄视场、星名、Tetra3 格式

## 视场覆盖

自动梯子覆盖 1–80°：默认 Tetra3rs → 密场峰值 → 放大峰值 → 超广角峰值 →
窄视场峰值。窄于 1° 的视场无法盲解，需要大概指向 + Gaia 锥形查询。
