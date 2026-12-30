/* mock NHEFS extract (60 simulated subjects) standing in for lab.nhefs */
libname lab ".";
data lab.nhefs;
  input seqn qsmk sex race age education exercise active smokeintensity smkintensity82_71 smokeyrs wt71 wt82 wt82_71 death yrdth modth;
  datalines;
1 1 0 0 67 5 1 2 23 8 37 80.5 83.5 3.0 0 . .
2 0 0 1 35 5 0 2 5 -7 17 80.8 85.7 4.9 1 91 11
3 1 1 1 47 1 1 2 35 -5 31 62.4 73.1 10.7 0 . .
4 0 0 1 63 1 2 2 29 -5 34 96.9 . . 0 . .
5 0 1 1 61 5 0 2 31 -3 25 57.5 71.0 13.5 1 92 2
6 0 0 1 49 4 0 0 14 -6 30 65.0 71.3 6.3 0 . .
7 1 0 1 26 3 2 1 25 -9 42 72.8 70.1 -2.7 0 . .
8 0 0 1 70 3 0 2 40 -2 5 83.7 84.3 0.6 0 . .
9 0 0 0 55 1 0 2 10 -2 39 60.0 56.8 -3.2 0 . .
10 0 1 1 72 1 1 1 14 -1 20 71.1 77.5 6.4 0 . .
11 0 0 0 33 5 0 1 9 -1 28 56.5 46.9 -9.6 0 . .
12 0 0 0 55 1 2 2 14 -2 11 91.9 86.2 -5.7 0 . .
13 0 1 1 46 1 2 1 10 -2 19 64.0 62.5 -1.5 0 . .
14 1 0 1 60 4 0 1 30 -8 28 56.7 60.4 3.7 0 . .
15 0 0 0 61 4 2 2 35 2 27 67.7 69.3 1.6 0 . .
16 0 1 1 72 2 2 2 23 9 27 90.8 86.0 -4.8 0 . .
17 0 0 1 70 4 2 0 26 7 4 91.5 85.1 -6.4 0 . .
18 0 0 0 52 4 1 1 28 -5 4 74.8 73.2 -1.6 0 . .
19 0 0 0 61 1 1 2 25 4 4 53.0 58.7 5.7 0 . .
20 1 1 1 45 3 0 1 25 1 21 93.7 93.7 -0.0 0 . .
21 0 0 1 44 5 0 1 18 8 7 90.4 94.1 3.7 0 . .
22 0 1 0 36 4 2 2 20 -10 26 94.3 99.6 5.3 0 . .
23 0 1 1 48 5 2 1 26 -4 4 90.9 89.4 -1.5 0 . .
24 1 1 0 61 4 1 0 30 -6 41 80.8 83.4 2.6 0 . .
25 0 0 0 44 2 2 2 31 -2 12 51.3 56.9 5.6 1 84 4
26 0 0 0 43 4 0 0 27 5 12 61.7 64.5 2.8 1 89 8
27 1 0 0 38 2 2 0 15 7 25 66.2 74.3 8.1 0 . .
28 0 0 0 59 1 1 2 16 -10 34 96.0 103.9 7.9 0 . .
29 1 0 1 28 1 0 2 28 -8 20 93.6 . . 0 . .
30 0 1 1 29 2 2 0 18 -1 21 59.7 57.6 -2.1 0 . .
31 1 1 1 73 4 0 1 8 1 35 72.6 74.8 2.2 0 . .
32 0 1 1 55 4 1 2 13 10 26 61.1 72.6 11.5 0 . .
33 0 0 0 44 3 2 1 8 -7 41 53.3 54.3 1.0 0 . .
34 1 0 1 63 2 0 0 32 -1 26 65.5 . . 0 . .
35 1 0 0 29 4 0 0 33 0 41 71.4 74.5 3.1 0 . .
36 1 1 0 59 4 1 0 6 -3 31 93.2 103.6 10.4 0 . .
37 0 1 1 54 1 2 2 30 -5 3 69.8 71.8 2.0 0 . .
38 0 0 0 57 4 1 0 24 -6 30 50.3 57.6 7.3 0 . .
39 0 0 1 52 2 2 1 31 2 33 81.9 89.0 7.1 0 . .
40 0 1 1 50 3 0 0 36 9 10 70.9 75.6 4.7 0 . .
41 1 1 0 56 5 1 1 15 0 3 59.1 . . 0 . .
42 0 0 0 51 1 0 1 29 -6 41 90.1 93.8 3.7 0 . .
43 0 0 0 67 4 1 0 30 10 33 91.0 . . 0 . .
44 1 0 0 55 4 1 2 16 -9 34 88.7 83.3 -5.4 0 . .
45 0 1 1 65 5 1 1 27 -2 34 69.6 60.1 -9.5 0 . .
46 0 0 0 62 5 1 1 16 4 5 98.8 103.7 4.9 0 . .
47 1 0 1 48 1 0 0 6 2 38 73.4 79.3 5.9 0 . .
48 1 1 1 45 1 1 0 28 7 5 73.7 90.8 17.1 0 . .
49 0 1 1 71 2 2 1 29 4 42 86.4 85.9 -0.5 1 88 11
50 0 0 1 37 5 1 2 24 1 13 95.5 . . 0 . .
51 0 0 0 32 3 0 1 25 8 28 90.2 87.0 -3.2 0 . .
52 0 0 1 51 1 0 2 24 2 25 89.7 . . 0 . .
53 0 1 0 61 2 1 1 31 -6 17 64.2 71.4 7.2 0 . .
54 0 0 1 29 4 2 1 39 -7 20 72.8 72.6 -0.2 0 . .
55 0 0 0 46 3 1 1 7 9 14 86.1 89.1 3.0 0 . .
56 0 0 1 52 4 0 1 33 3 17 76.5 82.3 5.8 0 . .
57 0 0 0 67 4 1 1 18 4 18 54.7 53.6 -1.1 0 . .
58 0 1 0 73 1 2 2 28 1 13 60.4 60.7 0.3 0 . .
59 1 1 1 67 2 0 0 13 -9 25 92.9 95.5 2.6 1 86 11
60 0 1 1 36 4 2 2 39 -8 36 82.2 82.1 -0.1 1 84 6
;
run;

data nhefs;
set lab.nhefs;
run;

/**************************************************************
Standardizing the mean outcome to the baseline confounders
Data from NHEFS
***************************************************************/;

/* create a dataset with 3 copies of each subject */  
data onesample ;
  set nhefs ;
  label interv= "Intervention"; 
  interv = -1 ;    /* 1st copy: equal to original one */
  	output ; 
  interv = 0 ;     /* 2nd copy: treatment set to 0, outcome to missing */
  	qsmk = 0 ;
  	wt82_71 = . ;
  	output ;  
  interv = 1 ;     /* 3rd copy: treatment set to 1, outcome to missing*/
  	qsmk = 1 ;
  	wt82_71 = . ;
  	output ;    
run;


* linear model to estimate mean outcome conditional on treatment and confounders;
* parameters are estimated using original observations only (interv= -1) ;
* parameter estimates are used to predict mean outcome for observations with 
  treatment set to 0 (interv=0) and to 1 (innterv=1);
proc genmod data = onesample;
	class exercise active education;
	model wt82_71 = qsmk sex race age age*age education
				smokeintensity smokeintensity*smokeintensity smokeyrs smokeyrs*smokeyrs
				exercise active wt71 wt71*wt71
				qsmk*smokeintensity
				;
    output out = predicted_mean p = meanY ;
run;

* estimate mean outcome in each of the groups interv=0, and interv=1;
* this mean outcome is a weighted average of the mean outcomes in each combination 
	of values of treatment and confounders, that is, the standardized outcome;
proc means data = predicted_mean mean noprint;
  class interv ;
  var meanY ;
  types interv ;
  output out = results (keep = interv mean ) mean = mean ;
run;

proc print data = results noobs label ;
  title "Parametric g-formula";
  var interv mean ;
run;

