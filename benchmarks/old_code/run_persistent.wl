(* pp_hj baseline, persistent mode: one kernel stays alive and evaluates a list of phase-space points.

   This is what the old fifo mode was for. The kernel loads the old package, and (with preloading) the
   differential-equation matrices, the grid index and the form-factor expressions once, then runs the
   request loop of the script derived from expew_fifo.wls (or exphj1l.wls) by the edits of
   old_code_edits.py. Time and memory are measured inside the kernel for every request (persist_common.wl).

   Environment: PPHJ_OLD_SCRIPT (the derived script in the run tree), PPHJ_OLD_HASH_VERSION and the
   variables documented in persist_common.wl. *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1, "MKLThreadNumber" -> 1}];
pphjBoot = SessionTime[];
pphjScript = Environment["PPHJ_OLD_SCRIPT"];
If[!StringQ[pphjScript] || !FileExistsQ[pphjScript],
  Print["PPHJ SHIM: PPHJ_OLD_SCRIPT does not name a file"]; Exit[2]];
If[StringQ[Environment["PPHJ_OLD_HASH_VERSION"]] && Environment["PPHJ_OLD_HASH_VERSION"] =!= $Version,
  Print["PPHJ SHIM: the run tree was keyed for ", Environment["PPHJ_OLD_HASH_VERSION"],
    " but this kernel is ", $Version, "; rebuild it with setup_runtree.py"]; Exit[3]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "persist_common.wl"}]];
Block[{$ScriptCommandLine = {pphjScript}}, Get[pphjScript]];
Exit[0];
