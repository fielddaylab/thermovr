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

### `game_state` (per event, unchanged from the 1.0 migration)

Written every `LateUpdate` by `AnalyticsService.UpdateAllGameState()`. Measured at **~5,080
characters per event**: `seconds_from_launch`, `thermo_attributes` (Region, P, V, T, u, s, h, x),
`headset` pos/rot, nine `slider_*` objects, the full `current_lab` tree (every section, every task,
each with `AvailableTools` and `Prompts`), `current_section`, `current_task`, `play_score`,
`tablet_mode` and `platform`.

### `game_segment` (per event, NEW)

```json
{ "lab": 2, "section": 1, "task": 0 }
```

Three small ints — the segment identity triple and nothing more. The human-readable lab, section
and task names are already carried on every event inside `game_state`, so they are not duplicated
here.

### `player_history`

Not populated. The game already tracks lab progress per event inside `game_state`.

### Measured data cost

Serializer-accurate computation (not a runtime capture) over a 769-event representative window:
baseline 7,557,229 B -> enriched 7,612,597 B = **+0.73%**, far inside the 20% budget.
`event_id` contributes **+0.00%** because the baseline already sent `"event_id":9999`.

> **Follow-up worth having (not in this PR):** the gate passes trivially only because the baseline
> is already ~9.8 KB/event. Collapsing `current_lab.Sections` out of `game_state` — now that the
> `lab`/`section`/`task` indices live in `game_segment` — would cut roughly 2.6 KB/event (~26%)
> instead of adding 0.73%. That changes existing logging behaviour, so it needs a deliberate call.
