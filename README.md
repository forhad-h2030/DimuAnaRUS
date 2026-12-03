## Goal
The goal of this `DimuAnaRUS` module is to get the input data from a ROOT file (in DST format) and convert them into RUS (ROOT Universal Structure) format. This includes triggers, hits, true/reconstructed track or dimuon information, and event details. It supports a wide range of data formats such as integers, doubles, and booleans, and can store this data in flat, vector, or array formats.

# Output Tree (`tree`)
Every branch below is booked in `DimuAnaRUS::InitRun`. Groups other than the event-level one are written only when their mode is on.

## Modes
| Setter (in the Fun4All macro) | Default | Effect |
|-------------------------------|---------|--------|
| `SetMCTrueMode(bool)`         | off | Book the MC truth branches |
| `SetPtReWeight(bool)`         | off | Also store `ptReWeight` (needs `SetMCTrueMode(true)`) |
| `EnableSQHit(bool)`           | off | Book the hit-level branches |
| `SetRecoMode(bool)`           | off | Read reconstructed tracks |
| `SetRecoDimuMode(bool)`       | off | Book the reconstructed dimuon branches (needs `SetRecoMode(true)`) |
| `SetRecoDimuTgtMode(bool)`    | off | Keep only dimuons with target-hypothesis mass > 0.25 GeV and do not save events with no dimuon left (needs reco and reco dimuon modes). When off, every event is saved |
| `SetMCTriggerEmu(bool)`       | on  | Trigger emulation with MC roadset 131 (flag only) |
| `SetDataTriggerEmu(bool)`     | off | Trigger emulation with the run's roadset from `SQRun` (flag only; turns MC trigger emulation off) |

## Reconstructed dimuon selection
A pair from `SQRecDimuonVector_PM` is stored only if it passes all of:
1. Track vertex z > -690 cm for both muons.
2. |y at station 1| > 3 cm for both muons.
3. Target, dump and upstream chi2 all valid (>= 0) for both muons, with the target chi2 the smallest.
4. Target-hypothesis mass > 0 (> 0.25 GeV with `SetRecoDimuTgtMode(true)`).

The trigger emulator never removes pairs or events; it only sets `rec_dimuon_pass_trig` and `evtPassTrigEmu`. Apply it offline (e.g. `evtPassTrigEmu == 1`).

## Event-Level Variables (always)
| Variable Name    | Type     | Description |
|------------------|----------|-------------|
| `eventID`        | `int`    | Event identifier |
| `runID`          | `int`    | Run identifier |
| `spillID`        | `int`    | Spill identifier |
| `weight`         | `double` | Event weight from `SQMCEvent::get_weight()`; 1 if there is no `SQMCEvent` node |
| `evtPassTrigEmu` | `int`    | 1 if any stored reconstructed dimuon passes the trigger emulation, else 0 |

## Hit-Level Variables (`EnableSQHit(true)`)
Hits belonging to the MC truth tracks.

| Variable Name   | Type                  | Description |
|-----------------|-----------------------|-------------|
| `hitID`         | `std::vector<int>`    | Hit ID |
| `hitTrackID`    | `std::vector<int>`    | Track ID the hit belongs to |
| `processID`     | `std::vector<int>`    | Encoded process ID and source flag (target / dump / gap / upstream) of the hit's track; decode with `DecodeProcessID` and `DecodeSourceFlag` |
| `detectorID`    | `std::vector<int>`    | Detector ID |
| `elementID`     | `std::vector<int>`    | Element ID |
| `tdcTime`       | `std::vector<double>` | TDC time |
| `driftDistance` | `std::vector<double>` | Drift distance |

## Monte Carlo Truth-Level Variables (`SetMCTrueMode(true)`)
| Variable Name      | Type                  | Description |
|--------------------|-----------------------|-------------|
| `true_dimuon_mass` | `double`              | Mass of the first dimuon in `SQTruthDimuonVector` (-999 if none) |
| `true_dimuon_pT`   | `double`              | pT of that dimuon |
| `true_dimuon_xF`   | `double`              | xF of that dimuon |
| `ptReWeight`       | `double`              | E906 legacy Drell-Yan pT reweight (only with `SetPtReWeight(true)`) |
| `gCharge`          | `std::vector<int>`    | Charge of each truth track |
| `gTrackID`         | `std::vector<int>`    | Track ID of each truth track |
| `gvx`, `gvy`, `gvz`          | `std::vector<double>` | Vertex position |
| `gpx`, `gpy`, `gpz`          | `std::vector<double>` | Momentum at the vertex |
| `gx_st1`, `gy_st1`, `gz_st1` | `std::vector<double>` | Position at station 1 |
| `gpx_st1`, `gpy_st1`, `gpz_st1` | `std::vector<double>` | Momentum at station 1 |
| `gx_st3`, `gy_st3`, `gz_st3` | `std::vector<double>` | Position at station 3 |
| `gpx_st3`, `gpy_st3`, `gpz_st3` | `std::vector<double>` | Momentum at station 3 |

## Reconstructed Dimuon Variables (`SetRecoMode(true)` and `SetRecoDimuMode(true)`)
One entry per stored pair (see the selection above), in the same order in every vector. `pos` / `neg` refer to the mu+ / mu- track of the pair.

| Variable Name | Type | Description | Source |
|---------------|------|-------------|--------|
| `rec_dimuon_id` | `std::vector<int>` | Dimuon ID | `SRecDimuon::get_dimuon_id()` |
| `rec_dimuon_track_id_pos`, `rec_dimuon_track_id_neg` | `std::vector<int>` | Index of the mu+ / mu- track in `SQRecTrackVector` | `SRecDimuon::get_track_id_pos/neg()` |
| `rec_dimuon_x`, `rec_dimuon_y`, `rec_dimuon_z` | `std::vector<double>` | Dimuon vertex position (default vertexing) | `SRecDimuon::get_pos()` |
| `rec_dimuon_px_pos`, `rec_dimuon_py_pos`, `rec_dimuon_pz_pos` | `std::vector<double>` | mu+ momentum (default vertexing) | `SRecDimuon::get_mom_pos()` |
| `rec_dimuon_px_neg`, `rec_dimuon_py_neg`, `rec_dimuon_pz_neg` | `std::vector<double>` | mu- momentum (default vertexing) | `SRecDimuon::get_mom_neg()` |
| `rec_dimuon_px_pos_tgt`, `rec_dimuon_py_pos_tgt`, `rec_dimuon_pz_pos_tgt` | `std::vector<double>` | mu+ momentum, target hypothesis | `SRecDimuon::p_pos_target` after `calcVariables(1)` |
| `rec_dimuon_px_neg_tgt`, `rec_dimuon_py_neg_tgt`, `rec_dimuon_pz_neg_tgt` | `std::vector<double>` | mu- momentum, target hypothesis | `SRecDimuon::p_neg_target` after `calcVariables(1)` |
| `rec_dimuon_mass_tgt` | `std::vector<double>` | Dimuon mass, target hypothesis | `(p_pos_target + p_neg_target).M()` |
| `rec_dimuon_pass_trig` | `std::vector<int>` | 1 if the pair passes the trigger emulation (matched roads in opposite top/bottom halves), else 0 | `UtilTrack::FindMatchedRoads` |
| `rec_dimuon_chisq` | `std::vector<double>` | Dimuon vertex fit chi2 | `SRecDimuon::get_chisq()` |
| `rec_dimuon_chisq_pos`, `rec_dimuon_chisq_neg` | `std::vector<double>` | Track fit chi2 | `SRecTrack::get_chisq()` |
| `rec_dimuon_chisq_tgt_pos`, `rec_dimuon_chisq_tgt_neg` | `std::vector<double>` | Track chi2, target hypothesis | `SRecTrack::getChisqTarget()` |
| `rec_dimuon_chisq_dump_pos`, `rec_dimuon_chisq_dump_neg` | `std::vector<double>` | Track chi2, dump hypothesis | `SRecTrack::get_chisq_dump()` |
| `rec_dimuon_chisq_upstream_pos`, `rec_dimuon_chisq_upstream_neg` | `std::vector<double>` | Track chi2, upstream hypothesis | `SRecTrack::get_chisq_upstream()` |
| `rec_dimuon_x_pos_vtx`, `rec_dimuon_y_pos_vtx`, `rec_dimuon_z_pos_vtx` | `std::vector<double>` | mu+ track vertex position | `SRecTrack::get_pos_vtx()` |
| `rec_dimuon_x_neg_vtx`, `rec_dimuon_y_neg_vtx`, `rec_dimuon_z_neg_vtx` | `std::vector<double>` | mu- track vertex position | `SRecTrack::get_pos_vtx()` |
| `rec_dimuon_x_pos_st1`, `rec_dimuon_y_pos_st1`, `rec_dimuon_z_pos_st1` | `std::vector<double>` | mu+ position at station 1 | `SRecTrack::get_pos_st1()` |
| `rec_dimuon_x_neg_st1`, `rec_dimuon_y_neg_st1`, `rec_dimuon_z_neg_st1` | `std::vector<double>` | mu- position at station 1 | `SRecTrack::get_pos_st1()` |
| `rec_dimuon_px_pos_st1`, `rec_dimuon_py_pos_st1`, `rec_dimuon_pz_pos_st1` | `std::vector<double>` | mu+ momentum at station 1 | `SRecTrack::get_mom_st1()` |
| `rec_dimuon_px_neg_st1`, `rec_dimuon_py_neg_st1`, `rec_dimuon_pz_neg_st1` | `std::vector<double>` | mu- momentum at station 1 | `SRecTrack::get_mom_st1()` |
| `rec_dimuon_x_pos_st3`, `rec_dimuon_y_pos_st3`, `rec_dimuon_z_pos_st3` | `std::vector<double>` | mu+ position at station 3 | `SRecTrack::get_pos_st3()` |
| `rec_dimuon_x_neg_st3`, `rec_dimuon_y_neg_st3`, `rec_dimuon_z_neg_st3` | `std::vector<double>` | mu- position at station 3 | `SRecTrack::get_pos_st3()` |
| `rec_dimuon_px_pos_st3`, `rec_dimuon_py_pos_st3`, `rec_dimuon_pz_pos_st3` | `std::vector<double>` | mu+ momentum at station 3 | `SRecTrack::get_mom_st3()` |
| `rec_dimuon_px_neg_st3`, `rec_dimuon_py_neg_st3`, `rec_dimuon_pz_neg_st3` | `std::vector<double>` | mu- momentum at station 3 | `SRecTrack::get_mom_st3()` |

``` Compilation before running the Fun4All macro locally or in the grid                                                      
source setup.sh                                                                                       
cmake-this                                                                                            
make-this                                                                                             
```                                                                                                   
### Uses                                                                                              
#Converting DST to RUS
                                                                                                      
1. **Single DST File**                                                                                
   To convert a single DST file to RUS format, you can use the `Fun4Test.C` macro.                    
   Note: This macro is not configured to perform reconstruction or vertexing. Instead, it uses a vertexed DST file for processing into RUS format.  
                                                                                                      
   ```bash                                                                                            
   cd Convert                                                                                         
   root -b Fun4Test.C                                                                                 
                                                                                                      
2. **Processing Multiple DST Files**                                                                  
   If you have many DST files and want to process them locally or on the grid, use the following command:  

   ```bash
   ./gridsub.sh -j 1-5 -g -o

	1. `-j 1-5`: Specifies the range of input DST files to process (from the 1st row to the 5th one).
 	2. `-g`: Enables grid mode for processing.
	3. `-o`: Overwrites existing files.
