
ods _all_ close;
options nonotes;
/*ods html;*/

/*IMPORT ANALYTICAL DATA*/
proc import out= rdt
	datafile = "C:\Users\zhouy\Documents\GitHub-Bios\worstcase2-codes\Application\anadata\eg2.csv"
	dbms = csv replace;
	getnames = yes;
run;

proc import out= rdt_par
	datafile = "C:\Users\zhouy\Documents\GitHub-Bios\worstcase2-codes\Application\anadata\eg2-par.csv"
	dbms = csv replace;
	getnames = yes;
run;
data rdt_par;
set rdt_par(firstobs=1 obs=1);
run;

/*%let p1=0.6;*/
/*%let p2=0.6;*/
/*%let p3=0.6;*/
/*%let k=2000;*/
/*%let plvl=0;*/
/*%let seed=1234;*/
%macro wcb_pw_3nma(p1=,p2=,p3=,k=,plvl=0,seed=);
/*EXTRACT TAU*/
data dt_tau;
	set rdt_par;
	keep tau1 tau2 tau3;
proc transpose data=dt_tau out=dt_tau;
data dt_tau;
	set dt_tau;
	design=_N_;
	rename COL1 = tau;
	drop _NAME_;
proc sort data=dt_tau; 
	by design;
run;
proc sort data=rdt;
	by design;
run;

/*CREATE SIGMA2; ADN SORT DATA BY DESCENDING VARIANCE*/
data rdt2;
	merge rdt dt_tau;
	by design;
	sgm2 = seTE**2+tau**2;
proc sort data=rdt2;
	by design descending sgm2;
run;

/*COUNT N1 N2 N3 N4*/
proc freq data=rdt2;
   tables design / noprint out=dt_n;
run;

/*SEPARATE DATA INTO 2-ARM AND 3-ARM*/
data rdt_2arm;
set rdt2;
where narms=2;
inv_sgm2 = 1/sgm2;
inv_sgm = sqrt(inv_sgm2);
run;
proc means data=rdt_2arm noprint;
    class design;
    var inv_sgm2;
	output out=beta_d_sum
	sum=sum;
run;

proc iml;
    /* CALCULATE ALPHA AND BETA FOR DESIGN 1-3*/
    use beta_d_sum;
    read all var {design sum} into sum;
    close beta_d_sum;
	ind = loc(sum[, 1] >= 1); 
	sum = sum[ind, 2];


	qbeta= sum;

	qB123=(qbeta[1]+qbeta[3]||-qbeta[3])//(-qbeta[3]||qbeta[2]+qbeta[3]);
	
	left = inv(qB123);

	dt_left = left[1,]||left[2,];

	create left from dt_left[colname={l11 l12 l21 l22}];
    append from dt_left;
    close left;

quit;

/*GENERATE z VECTOR*/

data dt_z123;
call streaminit(&seed.); /* set seed */
do i = 1 to &k.; 
z1 = rand("Normal"); /* x ~ N(0,1) */
z2 = rand("Normal"); 
z3 = rand("Normal");
output;
end;
run;

proc optmodel Printlevel=&plvl.;

num k;
k=&k.;

num n{1..3}, n1, n2, n3;
read data dt_n into [_n_] n = COUNT;

n1=n[1];
n2=n[2];
n3=n[3];

number zk1{1..k}, zk2{1..k}, zk3{1..k};
read data dt_z123  	into [_n_] zk1 = z1 zk2 = z2 zk3 = z3;

num inv_sgm1 {1..n1}, inv_sgm2 {1..n2}, inv_sgm3 {1..n3};
read data rdt_2arm(where=(design=1)) 	into [_n_] inv_sgm1 = inv_sgm;
read data rdt_2arm(where=(design=2)) 	into [_n_] inv_sgm2 = inv_sgm;
read data rdt_2arm(where=(design=3)) 	into [_n_] inv_sgm3 = inv_sgm;

num L11, L12, L21, L22;
read data Left 	into L11=L11 L12=L12 L21=L21 L22=L22;

var psk1{1..n1,1..k}, psk2{1..n2,1..k}, psk3{1..n3,1..k};
var ps1{1..n1}, ps2{1..n2}, ps3{1..n3};

var a1, a2, a3;
/*CONSTRAINTS*/
con c11{i in 1..n1, j in 1..k}: 	0<= psk1[i,j]<=1;
con c12{i in 1..n1}: 				0<= ps1[i]<=1;
con c13{i in 1..n1}: 				ps1[i]=(1/k)*sum{j in 1..k} psk1[i,j];
con c14{i in 1..(n1-1)}: 			ps1[i]<=ps1[i+1]; 
con c15: 							&p1. <=(1/n1)*sum{i in 1..n1} ps1[i];

con c21{i in 1..n2, j in 1..k}: 	0<= psk2[i,j]<=1;
con c22{i in 1..n2}: 				0<= ps2[i]<=1;
con c23{i in 1..n2}: 				ps2[i]=(1/k)*sum{j in 1..k} psk2[i,j];
con c24{i in 1..(n2-1)}: 			ps2[i]<=ps2[i+1]; 
con c25: 							&p2. <=(1/n2)*sum{i in 1..n2} ps2[i];

con c31{i in 1..n3, j in 1..k}: 	0<= psk3[i,j]<=1;
con c32{i in 1..n3}: 				0<= ps3[i]<=1;
con c33{i in 1..n3}: 				ps3[i]=(1/k)*sum{j in 1..k} psk3[i,j];
con c34{i in 1..(n3-1)}: 			ps3[i]<=ps3[i+1]; 
con c35: 							&p3. <=(1/n3)*sum{i in 1..n3} ps3[i];


con d1: a1 = (1/k)*sum{i in 1..n1, j in 1..k} inv_sgm1[i]*zk1[j]*psk1[i,j]/ps1[i];
con d2: a2 = (1/k)*sum{i in 1..n2, j in 1..k} inv_sgm2[i]*zk2[j]*psk2[i,j]/ps2[i];
con d3: a3 = (1/k)*sum{i in 1..n3, j in 1..k} inv_sgm3[i]*zk3[j]*psk3[i,j]/ps3[i];

str solstatus, status;
max maxb_AB = L11*(a1-a3)+L12*(a2+a3);
solve;
solstatus = _SOLUTION_STATUS_;
create data maxb1 from k=k maxb_AB=maxb_AB st11=solstatus;
min minb_AB = L11*(a1-a3)+L12*(a2+a3);
solve;
solstatus = _SOLUTION_STATUS_;
create data minb1 from k=k minb_AB=minb_AB st12=solstatus;

max maxb_AC = L21*(a1-a3)+L22*(a2+a3);
solve;
solstatus = _SOLUTION_STATUS_;
create data maxb2 from k=k maxb_AC=maxb_AC st21=solstatus;
min minb_AC = L21*(a1-a3)+L22*(a2+a3);
solve;
solstatus = _SOLUTION_STATUS_;
create data minb2 from k=k minb_AC=minb_AC st22=solstatus;

max maxb_BC = -(L11*(a1-a3)+L12*(a2+a3))+(L21*(a1-a3)+L22*(a2+a3));
solve;
solstatus = _SOLUTION_STATUS_;
create data maxb3 from k=k maxb_BC=maxb_BC st31=solstatus;
min minb_BC = -(L11*(a1-a3)+L12*(a2+a3))+(L21*(a1-a3)+L22*(a2+a3));
solve;
solstatus = _SOLUTION_STATUS_;
create data minb3 from k=k minb_BC=minb_BC st32=solstatus;


data outdata; 
merge maxb1 maxb2 maxb3 minb1 minb2 minb3; by k;
p1=&p1.;
p2=&p2.;
p3=&p3.; 
run;

quit;

data result_pw;
  set result_pw outdata; 
run;

%mend wcb_pw_3nma;


data result_pw; run;
%wcb_pw_3nma(p1=1,p2=1,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.9,p2=0.9,p3=0.9, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.8,p2=0.8,p3=0.8, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.7,p2=0.7,p3=0.7, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.6,p2=0.6,p3=0.6, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.5,p2=0.5,p3=0.5, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.4,p2=0.4,p3=0.4, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.3,p2=0.3,p3=0.3, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.2,p2=0.2,p3=0.2, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.1,p2=0.1,p3=0.1, k=2000, plvl=0, seed=1234);


%wcb_pw_3nma(p1=0.8,p2=1,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.6,p2=1,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.4,p2=1,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=0.2,p2=1,p3=1, k=2000, plvl=0, seed=1234);

%wcb_pw_3nma(p1=1,p2=0.8,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=1,p2=0.6,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=1,p2=0.4,p3=1, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=1,p2=0.2,p3=1, k=2000, plvl=0, seed=1234);

%wcb_pw_3nma(p1=1,p2=1,p3=0.8, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=1,p2=1,p3=0.6, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=1,p2=1,p3=0.4, k=2000, plvl=0, seed=1234);
%wcb_pw_3nma(p1=1,p2=1,p3=0.2, k=2000, plvl=0, seed=1234);

%wcb_pw_3nma(p1=0.74,p2=0.66,p3=0.8, k=2000, plvl=0, seed=1234);

proc export data=result_pw
    outfile='C:\Users\zhouy\Documents\GitHub-Bios\worstcase2-codes\Application\SAS\result-pw-nma.csv'
    dbms=csv
    replace;
run;
