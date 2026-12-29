
ods _all_ close;
options nonotes;
/*ods html;*/

/*IMPORT ANALYTICAL DATA*/
proc import out= rdt
	datafile = "C:\Users\zhouy\Documents\GitHub-Bios\worstcase2-codes\Application\anadata\eg3.csv"
	dbms = csv replace;
	getnames = yes;
run;

proc import out= rdt_par
	datafile = "C:\Users\zhouy\Documents\GitHub-Bios\worstcase2-codes\Application\anadata\eg3-par.csv"
	dbms = csv replace;
	getnames = yes;
run;

%macro wcb_star_nma(p1=,p2=,p3=,p4=,p5=,p6=,p7=,p8=,p9=,p10=,p11=,p12=,k=,plvl=0,seed=);
/*CREATE SIGMA2; ADN SORT DATA BY DESCENDING VARIANCE*/
data rdt2;
	set rdt;
	sgm2 = seTE**2;
proc sort data=rdt2;
	by design descending sgm2;
run;

/*COUNT N1 N2 N3 N4*/
proc freq data=rdt2;
   tables design / noprint out=dt_n;
run;

data rdt_2arm;
set rdt2;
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
    read all var {design sum} into sum ;
    close beta_d_sum;
	ind = loc(sum[, 1] >= 1); 
	sum = sum[ind, 2];

	diagB= sum;	
	diagLeft = T(1/diagB);

	varNames = "t1":"t12";

	create left from diagLeft[colname=varNames];
    append from diagLeft;
    close left;

quit;

/*GENERATE z VECTOR*/

data dt_z123;
call streaminit(1234); /* set seed */
do i = 1 to &k.; 
z1 = rand("Normal"); /* x ~ N(0,1) */
z2 = rand("Normal"); 
z3 = rand("Normal");
z4 = rand("Normal"); 
z5 = rand("Normal");
z6 = rand("Normal"); 
z7 = rand("Normal");
z8 = rand("Normal"); 
z9 = rand("Normal");
z10 = rand("Normal"); 
z11 = rand("Normal");
z12 = rand("Normal");
output;
end;
run;

proc optmodel Printlevel=&plvl;

num k;
k=&k.;

num n{1..12}, n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12;
read data dt_n into [_n_] n = COUNT;

n1=n[1];
n2=n[2];
n3=n[3];
n4=n[4];
n5=n[5];
n6=n[6];
n7=n[7];
n8=n[8];
n9=n[9];
n10=n[10];
n11=n[11];
n12=n[12];

number zk1{1..k}, zk2{1..k}, zk3{1..k}, zk4{1..k}, zk5{1..k}, zk6{1..k};
number zk7{1..k}, zk8{1..k}, zk9{1..k}, zk10{1..k}, zk11{1..k}, zk12{1..k};
read data dt_z123  	into [_n_] zk1 = z1 zk2 = z2 zk3 = z3 zk4 = z4 zk5 = z5 zk6 = z6 zk7 = z7 zk8 = z8 zk9 = z9 zk10 = z10 zk11 = z11 zk12 = z12;

num inv_sgm1 {1..n1}, inv_sgm2 {1..n2}, inv_sgm3 {1..n3};
num inv_sgm4 {1..n4}, inv_sgm5 {1..n5}, inv_sgm6 {1..n6};
num inv_sgm7 {1..n7}, inv_sgm8 {1..n8}, inv_sgm9 {1..n9};
num inv_sgm10 {1..n10}, inv_sgm11 {1..n11}, inv_sgm12 {1..n12};

read data rdt_2arm(where=(design=1)) 	into [_n_] inv_sgm1 = inv_sgm;
read data rdt_2arm(where=(design=2)) 	into [_n_] inv_sgm2 = inv_sgm;
read data rdt_2arm(where=(design=3)) 	into [_n_] inv_sgm3 = inv_sgm;
read data rdt_2arm(where=(design=4)) 	into [_n_] inv_sgm4 = inv_sgm;
read data rdt_2arm(where=(design=5)) 	into [_n_] inv_sgm5 = inv_sgm;
read data rdt_2arm(where=(design=6)) 	into [_n_] inv_sgm6 = inv_sgm;
read data rdt_2arm(where=(design=7)) 	into [_n_] inv_sgm7 = inv_sgm;
read data rdt_2arm(where=(design=8)) 	into [_n_] inv_sgm8 = inv_sgm;
read data rdt_2arm(where=(design=9)) 	into [_n_] inv_sgm9 = inv_sgm;
read data rdt_2arm(where=(design=10)) 	into [_n_] inv_sgm10 = inv_sgm;
read data rdt_2arm(where=(design=11)) 	into [_n_] inv_sgm11 = inv_sgm;
read data rdt_2arm(where=(design=12)) 	into [_n_] inv_sgm12 = inv_sgm;

num l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,l12;
read data Left 	into l1=t1 l2=t2 l3=t3 l4=t4 l5=t5 l6=t6 l7=t7 l8=t8 l9=t9 l10=t10 l11=t11 l12=t12;


var psk1{1..n1,1..k}, psk2{1..n2,1..k}, psk3{1..n3,1..k}, psk4{1..n4,1..k}, psk5{1..n5,1..k}, psk6{1..n6,1..k};
var psk7{1..n7,1..k}, psk8{1..n8,1..k}, psk9{1..n9,1..k}, psk10{1..n10,1..k}, psk11{1..n11,1..k}, psk12{1..n12,1..k};
var ps1{1..n1}, ps2{1..n2}, ps3{1..n3}, ps4{1..n4}, ps5{1..n5}, ps6{1..n6};
var ps7{1..n7}, ps8{1..n8}, ps9{1..n9}, ps10{1..n10}, ps11{1..n11}, ps12{1..n12};

var a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12;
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

con c41{i in 1..n4, j in 1..k}: 	0<= psk4[i,j]<=1;
con c42{i in 1..n4}: 				0<= ps4[i]<=1;
con c43{i in 1..n4}: 				ps4[i]=(1/k)*sum{j in 1..k} psk4[i,j];
con c44{i in 1..(n4-1)}: 			ps4[i]<=ps4[i+1]; 
con c45: 							&p4. <=(1/n4)*sum{i in 1..n4} ps4[i];

con c51{i in 1..n5, j in 1..k}: 	0<= psk5[i,j]<=1;
con c52{i in 1..n5}: 				0<= ps5[i]<=1;
con c53{i in 1..n5}: 				ps5[i]=(1/k)*sum{j in 1..k} psk5[i,j];
con c54{i in 1..(n5-1)}: 			ps5[i]<=ps5[i+1]; 
con c55: 							&p5. <=(1/n5)*sum{i in 1..n5} ps5[i];

con c61{i in 1..n6, j in 1..k}: 	0<= psk6[i,j]<=1;
con c62{i in 1..n6}: 				0<= ps6[i]<=1;
con c63{i in 1..n6}: 				ps6[i]=(1/k)*sum{j in 1..k} psk6[i,j];
con c64{i in 1..(n6-1)}: 			ps6[i]<=ps6[i+1]; 
con c65: 							&p6. <=(1/n6)*sum{i in 1..n6} ps6[i];

con c71{i in 1..n7, j in 1..k}: 	0<= psk7[i,j]<=1;
con c72{i in 1..n7}: 				0<= ps7[i]<=1;
con c73{i in 1..n7}: 				ps7[i]=(1/k)*sum{j in 1..k} psk7[i,j];
con c74{i in 1..(n7-1)}: 			ps7[i]<=ps7[i+1]; 
con c75: 							&p7. <=(1/n7)*sum{i in 1..n7} ps7[i];

con c81{i in 1..n8, j in 1..k}: 	0<= psk8[i,j]<=1;
con c82{i in 1..n8}: 				0<= ps8[i]<=1;
con c83{i in 1..n8}: 				ps8[i]=(1/k)*sum{j in 1..k} psk8[i,j];
con c84{i in 1..(n8-1)}: 			ps8[i]<=ps8[i+1]; 
con c85: 							&p8. <=(1/n8)*sum{i in 1..n8} ps8[i];

con c91{i in 1..n9, j in 1..k}: 	0<= psk9[i,j]<=1;
con c92{i in 1..n9}: 				0<= ps9[i]<=1;
con c93{i in 1..n9}: 				ps9[i]=(1/k)*sum{j in 1..k} psk9[i,j];
con c94{i in 1..(n9-1)}: 			ps9[i]<=ps9[i+1]; 
con c95: 							&p9. <=(1/n9)*sum{i in 1..n9} ps9[i];

con c101{i in 1..n10, j in 1..k}: 	0<= psk10[i,j]<=1;
con c102{i in 1..n10}: 				0<= ps10[i]<=1;
con c103{i in 1..n10}: 				ps10[i]=(1/k)*sum{j in 1..k} psk10[i,j];
con c104{i in 1..(n10-1)}: 			ps10[i]<=ps10[i+1]; 
con c105: 							&p10. <=(1/n1)*sum{i in 1..n10} ps10[i];

con c111{i in 1..n11, j in 1..k}: 	0<= psk11[i,j]<=1;
con c112{i in 1..n11}: 				0<= ps11[i]<=1;
con c113{i in 1..n11}: 				ps11[i]=(1/k)*sum{j in 1..k} psk11[i,j];
con c114{i in 1..(n11-1)}: 			ps11[i]<=ps11[i+1]; 
con c115: 							&p11. <=(1/n11)*sum{i in 1..n11} ps11[i];

con c121{i in 1..n12, j in 1..k}: 	0<= psk12[i,j]<=1;
con c122{i in 1..n12}: 				0<= ps12[i]<=1;
con c123{i in 1..n12}: 				ps12[i]=(1/k)*sum{j in 1..k} psk12[i,j];
con c124{i in 1..(n12-1)}: 			ps12[i]<=ps12[i+1]; 
con c125: 							&p12. <=(1/n12)*sum{i in 1..n12} ps12[i];


con d1:		a1 = (1/k)*sum{i in 1..n1, j in 1..k} inv_sgm1[i]*zk1[j]*psk1[i,j]/ps1[i];
con d2:		a2 = (1/k)*sum{i in 1..n2, j in 1..k} inv_sgm2[i]*zk2[j]*psk2[i,j]/ps2[i];
con d3:		a3 = (1/k)*sum{i in 1..n3, j in 1..k} inv_sgm3[i]*zk3[j]*psk3[i,j]/ps3[i];
con d4:		a4 = (1/k)*sum{i in 1..n4, j in 1..k} inv_sgm4[i]*zk4[j]*psk4[i,j]/ps4[i];
con d5:		a5 = (1/k)*sum{i in 1..n5, j in 1..k} inv_sgm5[i]*zk5[j]*psk5[i,j]/ps5[i];
con d6:		a6 = (1/k)*sum{i in 1..n6, j in 1..k} inv_sgm6[i]*zk6[j]*psk6[i,j]/ps6[i];
con d7:		a7 = (1/k)*sum{i in 1..n7, j in 1..k} inv_sgm7[i]*zk7[j]*psk7[i,j]/ps7[i];
con d8:		a8 = (1/k)*sum{i in 1..n8, j in 1..k} inv_sgm8[i]*zk8[j]*psk8[i,j]/ps8[i];
con d9:		a9 = (1/k)*sum{i in 1..n9, j in 1..k} inv_sgm9[i]*zk9[j]*psk9[i,j]/ps9[i];
con d10:	a10 = (1/k)*sum{i in 1..n10, j in 1..k} inv_sgm10[i]*zk10[j]*psk10[i,j]/ps10[i];
con d11:	a11 = (1/k)*sum{i in 1..n11, j in 1..k} inv_sgm11[i]*zk11[j]*psk11[i,j]/ps11[i];
con d12:	a12 = (1/k)*sum{i in 1..n12, j in 1..k} inv_sgm12[i]*zk12[j]*psk12[i,j]/ps12[i];


str solstatus, status;
max maxb_AG = l6*a6;
solve;
solstatus = _SOLUTION_STATUS_;
create data maxb1 from k=k maxb_AG=maxb_AG st11=solstatus;
min minb_AG = l6*a6;
solve;
solstatus = _SOLUTION_STATUS_;
create data minb1 from k=k minb_AG=minb_AG st12=solstatus;

/*max maxb_AH = l7*a7;*/
/*solve;*/
/*solstatus = _SOLUTION_STATUS_;*/
/*create data maxb2 from k=k maxb_AH=maxb_AH st21=solstatus;*/
/*min minb_AH = l7*a7;*/
/*solve;*/
/*solstatus = _SOLUTION_STATUS_;*/
/*create data minb2 from k=k minb_AH=minb_AH st22=solstatus;*/

max maxb_AI = l8*a8;
solve;
solstatus = _SOLUTION_STATUS_;
create data maxb2 from k=k maxb_AI=maxb_AI st21=solstatus;
min minb_AI = l8*a8;
solve;
solstatus = _SOLUTION_STATUS_;
create data minb2 from k=k minb_AI=minb_AI st22=solstatus;

max maxb_GI = l8*a8-l6*a6;
solve;
solstatus = _SOLUTION_STATUS_;
create data maxb3 from k=k maxb_GI=maxb_GI st31=solstatus;
min minb_GI = l8*a8-l6*a6;
solve;
solstatus = _SOLUTION_STATUS_;
create data minb3 from k=k minb_GI=minb_GI st32=solstatus;

data outdata; 
merge maxb1 maxb2 maxb3 minb1 minb2 minb3; by k; 
p6=&p6.;
p8=&p8.;
run;

quit;

data result_star;
  set result_star outdata; 
run;
%mend wcb_star_nma;

data result_star; run;
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=1,p7=1,p8=1,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.9,p7=1,p8=0.9,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.8,p7=1,p8=0.8,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.7,p7=1,p8=0.7,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.6,p7=1,p8=0.6,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.5,p7=1,p8=0.5,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.4,p7=1,p8=0.4,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.3,p7=1,p8=0.3,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.2,p7=1,p8=0.2,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.1,p7=1,p8=0.1,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);


%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.8,p7=1,p8=1,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.6,p7=1,p8=1,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.4,p7=1,p8=1,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.2,p7=1,p8=1,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);

%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=1,p7=1,p8=0.8,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=1,p7=1,p8=0.6,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=1,p7=1,p8=0.4,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);
%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=1,p7=1,p8=0.2,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);

%wcb_star_nma(p1=1,p2=1,p3=1,p4=1,p5=1,p6=0.6,p7=1,p8=0.625,p9=1,p10=1,p11=1,p12=1, k=2000, plvl=0, seed=1234);


proc export data=result_star
    outfile='C:\Users\zhouy\Documents\GitHub-Bios\worstcase2-codes\Application\SAS\result-star-nma.csv'
    dbms=csv
    replace;
run;
