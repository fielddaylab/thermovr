# VR Thermodynamics Simulator

This is a Unity-based simulation of the thermodynamics properties of water, targeting the Oculus Quest device.

Unity Version: 2021.3.23f1

## Build Steps

* Clone
* Install correct unity version (w/ Android Build Support)
* Switch to the "develop" branch for active development
* Open project in Unity
* Navigate to Edit -> Project Settings -> Editor -> Unity Remote. If "Device" is set to "None", set it to "Any Android Device".
* Hit play to enter Play Mode


## OGD 1.0 Telemetry Schema

This game logs through `com.fieldday.opengamedata-unity` **3.0.0-rc1** using OpenGameData
**event schema v1.0**. The endpoint and schema version are inherited from the logging module and
are not set by the game.

### Elements sent on every event

| element | source | notes |
|---|---|---|
| `game_id` | module | `THERMOVR` |
| `session_id`, `player_id`, `instance_id` | module | upload header |
| `timestamp` | module | local time with UTC offset |
| `game_time` | module | seconds since session start |
| `session_sequence_index` | module | monotonic per session |
| `source_version`, `game_version` | module | application version |
| `schema_version` | module | 1.0 |
| `log_version` | game | `4` |
| `condition` | module | build branch |
| `platform` | module | OS, device model, Unity version |
| `event_name` | game | the game-specific name, unchanged |
| **`event_id`** | game | **standard catalog code (see below)** |
| `event_data` | game | per-event payload, unchanged |
| **`game_state`** | game | see below |
| **`game_segment`** | game | see below |
| **`player_history`** | game | upload header, once per request |

### `event_id`

Every logging call site now passes a reserved code from the OpenGameData event catalog
(`opengamedata/ogd-standards` -> `events/0004_catalog.md`), referenced through the generated
`OGD.OGDEvents` constants rather than as a bare integer. Events previously logged by name only were
sent with the standard's `9999` ("logged without an event id"); `event_name` is unchanged, so no
existing query breaks.

#### Event code mapping (ThermoVR)

All 86 `NewEvent` call sites now carry a catalog code. Highlights:

| event_name | event_id | catalog type |
|---|---|---|
| `game_start` | 1000 | ApplicationLaunched |
| `session_start` | 1100 | SessionStarted |
| `click_new_game` | 1104 | SessionReset |
| `headset_on` / `headset_off` | 1002 / 1003 | App Foregrounded / Backgrounded |
| `click_close_title_screen` | 1201 | CloseMainMenu |
| `click_display_credits` / `click_close_credits` | 1202 / 1203 | Menu nav |
| `click_view_settings` | 1300 | OpenSettings |
| `click_toggle_setting` / `click_toggle_title_setting` | 1301 | ChangeSetting |
| `select_lab` / `complete_lab` | 3100 / 3101 | Start / EndSegmentLevel |
| `complete_section` | 3111 | EndSubsegmentRound |
| `target_state_task_began` / `_ended` | 3200 / 3201 | Start / EndSegmentQuestObjective |
| `complete_task` | 3201 | EndSegmentQuestObjective |
| `target_state_lost` | 3202 | AbandonSegmentQuestObjective |
| `click_game_start` / `click_game_stop` | 3000 / 3001 | Start / EndGlobalSegment |
| `enter_nudge_mode` / `nudge_hint_displayed` | 2510 | StartHint |
| `exit_nudge_mode` | 2511 | CompleteHint |
| `nudge_hint_hidden` | 2512 | ClearHint |
| `click_submit_answer` | 4000 | SubmitResponse |
| `click_reset_quiz` / `set_invalid_tool_val` | 4001 | CancelSubmission |
| `grab_tablet` / `grab_graph_ball` / `grab_tool_slider` / `grab_workstation_handle` | 4100 | PickUpObject |
| `release_tablet` / `release_graph_ball` / `release_tool_slider` / `release_workstation_handle` | 4101 | PlaceObjectValid |
| `click_rotate_graph_cw` / `_ccw` | 4104 | StartRotateObject |
| `click_select_answer` / `click_deselect_answer` | 4200 / 4201 | Select / DeselectObject |
| `click_tool_toggle` | 4202 | ActivateObject |
| `target_state_entered` | 4203 | ChangeObjectState |
| `gaze_object_end` | 4204 | InspectObject |
| `click_tool_increase` / `_decrease` / `move_tool_slider` / `set_tool_val` | 4603 | AdjustParameter |
| `click_clear_heat_meter` / `click_clear_work_meter` | 4603 | AdjustParameter |
| `click_task_assigned` / `click_game_target_assigned` | 4600 | Assign |
| `click_select_section` / `click_select_task` | 4700 | SelectSegment |
| `click_edit_tool_val` / `click_open_word_bank` | 4701 | OpenInterface |
| `cancel_edit_tool_val` | 4707 | CancelSelection |
| `click_lab_mode` / `click_sandbox_mode` / `click_game_mode` | 4708 | SwitchView |
| `viewport_data` / `left_hand_data` / `right_hand_data` | 7205 | RepositionEnvironmentElement |
| `simulation_data` | 7304 | AdvanceSimulation |
| `click_reset_sim` | 7305 | ResetSimulation |
| `click_game_score_reset` | 7122 | UpdateCounter |
| `title_screen_displayed` / `lab_menu_displayed` / `word_bank_displayed` | 7500 | DisplayInterfaceElement |
| `section_list_displayed` / `task_list_displayed` | 7500 | DisplayInterfaceElement |
| `title_screen_closed` / `word_bank_closed` | 7501 | HideInterfaceElement |
| `tool_locked` / `tool_unlocked` | 7504 / 7503 | Disable / EnableInterfaceElement |

### `game_state` (per event, slimmed by the game_state diet)

Written every `LateUpdate` by `AnalyticsService.UpdateAllGameState()`: `seconds_from_launch`,
`thermo_attributes` (Region, P, V, T, u, s, h, x), `headset` pos/rot, nine `slider_*` objects,
`current_lab`, `current_section`, `current_task`, `play_score`, `tablet_mode` and `platform`.

Computed at **1,261 characters per event** (serializer-accurate; see "Measured data cost").

Three things were removed because they carried no information:

| Removed | Why |
|---|---|
| `current_lab.Sections` | Always serialised as `[]` (14 chars). `m_GSLab` is assigned at exactly one site (`OnPreActivateLab`) via `LabInfoToLabLogData(..., includeSections: false)`, which sets `Sections = null`. |
| `current_section.Tasks` | Always serialised as `[]` (11 chars). Both `game_state` assignment sites call `TopicInfoToSectionLogData(..., overrideTaskSections: true)`, which skips the task loop. |
| `current_section.LabName`, `current_task.LabName` | Byte-identical to `current_lab.LabName` in the same payload (68 chars for this lab) — the lab name was paid three times per event. |

What is **kept**, because it is player state rather than structure: `PercentComplete`,
`IsActive`/`IsComplete` on lab, section and task, the section `Description`, and the active task's
`Category`, `AvailableTools` and `Prompts`.

Nothing analysts could previously reconstruct is lost. The full section and task tree, including
each task's `AvailableTools` and `Prompts`, is still logged as `event_data` on `click_lab_mode`,
`lab_menu_displayed`, `section_list_displayed`, `task_list_displayed`, `complete_section` and
`complete_lab` — those call sites use `JsonConvert` and are untouched. Per-event rows join to that
structure through `game_segment`.

### `game_segment` (per event)

```json
{ "lab": 2, "section": 1, "task": 0 }
```

Three small ints — the segment identity triple and nothing more. It is what makes the removals above
safe: every event still states exactly which lab, section and task it belongs to.

### `player_history`

Not populated. The game already tracks lab progress per event inside `game_state`.

### Measured data cost

Serializer-accurate computation, **not** a runtime capture — there is no local Unity. Model built
from `OGDLog.cs` (escape -> base64 -> `EscapePostData`) plus the game's own `JsonBuilder.cs`.

Representative session, unchanged across both rounds so the numbers stay comparable: a 60-second
window at 72 fps = **769 events in 39 POSTs of 20**, dominated by `PositionTracker`'s
`viewport_data` / `left_hand_data` / `right_hand_data` / `simulation_data` dumps (144 per channel).

| Stage | total | per event | vs baseline |
|---|---|---|---|
| baseline (`OGD1.0` head) | 3,271,751 B | 4,254.6 B | — |
| + enrichment (`event_id` + `game_segment`) | 3,327,119 B | 4,326.6 B | **+1.69%** |
| + drop the empty `Sections[]` / `Tasks[]` | 3,297,443 B | 4,288.0 B | **+0.79%** |
| + drop the duplicated `LabName` ×2 | 3,219,459 B | 4,186.6 B | **−1.60%** |

The diet removes **−3.24%** relative to the enriched branch, and the full stack now lands
**below** the original baseline. `event_id` contributes +0.00%, because the baseline already sent
`"event_id":9999` for every event.

Per-event `game_state` across the stack: 1,354 chars on PR #7 -> 1,329 after the empty arrays go
-> 1,261 after the duplicate lab name goes.

> **Correction to the enrichment round.** That round reported `game_state` at ~5,080 chars/event
> and a +0.73% enrichment cost, on the assumption that `current_lab.Sections` and
> `current_section.Tasks` were fully populated per event. They are not — both are empty arrays in
> this build, and the real `game_state` is ~1,354 chars/event. The overstated denominator is what
> made enrichment look cheaper than it is; the honest figure is **+1.69%**. It follows that the
> hoped-for "~2.6 KB/event, ~26%" saving from dropping `Sections` does not exist: that array costs
> 14 characters. The savings booked above are real but an order of magnitude smaller.
