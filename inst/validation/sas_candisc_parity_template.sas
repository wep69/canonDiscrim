/* canonDiscrim SAS PROC CANDISC parity template.
   Replace WORK.CDADATA and the variable names with the frozen benchmark data. */
proc candisc data=WORK.CDADATA out=WORK.CDA_OUT outstat=WORK.CDA_OUTSTAT;
   class treatment;
   var x1 x2 x3 x4 x5;
run;

proc export data=WORK.CDA_OUT outfile="candisc_out.csv" dbms=csv replace;
run;
proc export data=WORK.CDA_OUTSTAT outfile="candisc_outstat.csv" dbms=csv replace;
run;
