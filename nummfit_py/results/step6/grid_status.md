| sample | jobs | ok | empty | pool | crash | pending | median wall of ok jobs |
|---|---:|---:|---:|---:|---:|---:|---:|
| overlay_nominal | 250 | 250 | 0 | 0 | 0 | 0 | 47 min |
| overlay_calibup | 250 | 176 | 0 | 66 | 7 | 1 | 17 min |
| overlay_calibdown | 250 | 101 | 0 | 144 | 3 | 2 | 22 min |
| overlay_ckvup | 250 | 32 | 0 | 209 | 4 | 5 | 31 min |
| overlay_ckvdown | 250 | 0 | 250 | 0 | 0 | 0 |  |
| overlay_lightlevelup | 250 | 34 | 0 | 214 | 2 | 0 | 32 min |
| overlay_lightleveldown | 250 | 21 | 0 | 229 | 0 | 0 | 14 min |
| nd_nominal | 3000 | 424 | 0 | 2517 | 14 | 45 | 26 min |
| nd_calibup | 1000 | 73 | 0 | 344 | 581 | 2 | 18 min |
| nd_calibdown | 1000 | 58 | 0 | 449 | 486 | 7 | 56 min |
| nd_ckvup | 1000 | 149 | 0 | 826 | 18 | 7 | 29 min |
| nd_ckvdown | 1000 | 61 | 0 | 937 | 0 | 2 | 64 min |
| nd_lightlevelup | 1000 | 79 | 0 | 459 | 462 | 0 | 46 min |
| nd_lightleveldown | 1000 | 47 | 0 | 324 | 622 | 7 | 59 min |
| nd_calibshape | 1000 | 7 | 0 | 241 | 750 | 2 | 24 min |
| nd_detectorageing | 1000 | 0 | 1000 | 0 | 0 | 0 |  |
| mec_nominal | 250 | 6 | 0 | 51 | 193 | 0 | 31 min |
| mec_calibup | 250 | 71 | 0 | 80 | 99 | 0 | 13 min |
| mec_calibdown | 250 | 10 | 0 | 140 | 100 | 0 | 33 min |
| mec_ckvup | 250 | 16 | 0 | 158 | 76 | 0 | 9 min |
| mec_ckvdown | 250 | 72 | 0 | 100 | 78 | 0 | 13 min |
| mec_llup | 250 | 0 | 0 | 0 | 250 | 0 |  |
| mec_lldown | 250 | 13 | 0 | 127 | 110 | 0 | 29 min |
| mec_calibshape | 250 | 6 | 0 | 108 | 136 | 0 | 31 min |
| mec_aging | 250 | 9 | 0 | 133 | 108 | 0 | 18 min |
| **total** | 15000 | 1715 | 1250 | 7856 | 4099 | 80 | |

First failure per sample and class:
- overlay_calibup, job 220: Error in <TNetXNGFile::ReadBuffers>: [ERROR] Server responded with an error: [3010] org.dcache.uuid is no longer valid.
- overlay_calibup, job 237: Pool unavailable
- overlay_calibdown, job 211: Error in <TNetXNGFile::ReadBuffers>: [ERROR] Server responded with an error: [3010] org.dcache.uuid is no longer valid.
- overlay_calibdown, job 141: Pool unavailable
- overlay_ckvup, job 117: Pool unavailable
- overlay_ckvup, job 84: Error in <TNetXNGFile::ReadBuffers>: [ERROR] Server responded with an error: [3010] org.dcache.uuid is no longer valid.
- overlay_lightlevelup, job 186: Error in <TNetXNGFile::ReadBuffers>: [ERROR] Server responded with an error: [3012] Internal timeout
- overlay_lightlevelup, job 42: Pool unavailable
- overlay_lightleveldown, job 156: Pool unavailable
- nd_nominal, job 169: Error in <TNetXNGFile::ReadBuffers>: [ERROR] Server responded with an error: [3012] Internal timeout
- nd_nominal, job 114: Pool unavailable
- nd_calibup, job 47: no error line (killed or evicted?)
- nd_calibup, job 70: Pool unavailable
- nd_calibdown, job 220: no error line (killed or evicted?)
- nd_calibdown, job 18: Pool unavailable
- nd_ckvup, job 637: Error in <TNetXNGFile::ReadBuffers>: [ERROR] Server responded with an error: [3012] Internal timeout
- nd_ckvup, job 490: Pool unavailable
- nd_ckvdown, job 404: Pool unavailable
- nd_lightlevelup, job 60: no error line (killed or evicted?)
- nd_lightlevelup, job 555: Pool unavailable
- nd_lightleveldown, job 3: no error line (killed or evicted?)
- nd_lightleveldown, job 164: Pool unavailable
- nd_calibshape, job 2: no error line (killed or evicted?)
- nd_calibshape, job 503: Pool unavailable
- mec_nominal, job 19: no error line (killed or evicted?)
- mec_nominal, job 185: Pool unavailable
- mec_calibup, job 188: no error line (killed or evicted?)
- mec_calibup, job 116: Pool unavailable
- mec_calibdown, job 23: no error line (killed or evicted?)
- mec_calibdown, job 55: Pool unavailable
- mec_ckvup, job 23: no error line (killed or evicted?)
- mec_ckvup, job 84: Pool unavailable
- mec_ckvdown, job 76: no error line (killed or evicted?)
- mec_ckvdown, job 241: Pool unavailable
- mec_llup, job 4: no error line (killed or evicted?)
- mec_lldown, job 9: no error line (killed or evicted?)
- mec_lldown, job 20: Pool unavailable
- mec_calibshape, job 2: no error line (killed or evicted?)
- mec_calibshape, job 104: Pool unavailable
- mec_aging, job 10: no error line (killed or evicted?)
- mec_aging, job 36: Pool unavailable
