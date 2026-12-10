<!--
SHORT MR description (Mark Abraham asked for about a paragraph, so it can become the commit message).
Details moved to GITLAB_COMMENT_WORKITEM_5850.md (post it on the work item) and GITLAB_COMMENT_MR6585.md (short pointer comment on the MR).
Paste only the text below the line into the MR description.
-->

**Title:** x2top: use the MINFF M-O-H force constant as default for hydrogen angles

---

The default of `-ktH` with `-ff min` was 110, which is the equilibrium angle of the M-O-H bend in degrees, not its force constant. The MINFF reference is 15 kcal/mol/rad^2 = 125.52 kJ/mol/rad^2 for Al, Si, Fe and Ca, so the angles involving hydrogen came out about 12% too soft. The default is now 125.52. For Mg the MINFF value is 50.208, which the help text and release note now give as the `-ktH` setting for minerals where Mg is the only metal with hydroxyl groups (brucite, talc, hectorite). The reference data of the eight tests that use the default `-ktH` are updated, and the `-kt` help text now says that its default is 500 with `-ff min`.

Fixes #5850
