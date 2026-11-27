# Sample input for the mud-window tutorial

## `well_logs.csv`

This is the **sample CSV** for the Medium article
[Using Stress Polygons Explain Your Mud Window](https://medium.com/@kyle-t-jones/using-stress-polygons-explain-your-mud-window-a-python-workflow-for-drilling-da7da7bf4987).

| Column | Unit | Required |
|--------|------|----------|
| `DEPTH` | meters | yes |
| `RHOB` | g/cc | yes |
| `GR` | API | optional |
| `NPHI` | fraction | optional |
| `WELL` | text | optional |

The curve covers **BAKKEN_42H**-style depths from **2600 to 3350 m**, with bulk density near **2.45 g/cc** and denser streaks toward **2.60 g/cc**. It is a **synthetic tutorial sample** built to match the article’s depth range and density story so the workflow is reproducible without private NDIC extracts.

Direct raw URL after publish:

`https://raw.githubusercontent.com/kylejones200/using-stress-polygons-explain-your-mud-window/main/data/well_logs.csv`
