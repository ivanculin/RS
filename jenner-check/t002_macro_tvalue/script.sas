/* mock input standing in for the GEN data set that %GENERATOR builds */
data gen;
  call streaminit(22334);
  do delta=-2 to 2 by 2;
    do sampleid=1 to 2;
      do cc=1 to 2;
        do i=1 to 8;
          x = delta*(cc=1) + 2*rand("NORMAL");
          output;
        end;
      end;
    end;
  end;
  keep delta sampleid cc x;
run;

%MACRO TVALUE(N1,N2);
%LET DF=%EVAL(&N1+&N2-2);		/* stupnjevi slobode t statistike	*/

 

/*	T statistiku racunamo u dva koraka	*/

/*	Racunamo statistike koja su nam potrebne za racunanje t statistike	*/
/*	Racunamo statistike odvojeno za uzorke po replikacijama */ 

PROC MEANS DATA=GEN(WHERE=(Cc=1)) NOPRINT;
	VAR X;
	BY DELTA SAMPLEID;
	OUTPUT OUT=T_C1	MEAN=M1_X STD=STD1_X;
RUN;

PROC MEANS DATA=GEN(WHERE=(Cc=2)) NOPRINT;
	VAR X;
	BY DELTA SAMPLEID;
	OUTPUT OUT=T_C2	MEAN=M2_X STD=STD2_X;
RUN;

/*	Spajamo outpute i racunamo t statistiku testa	i usoredujemo sa 	*/
/*	kriticnom vrijednosti, za alfa=0.01. U varijablu rejecth0_n spremamo	*/
/*	podatak (oznaka 1) ukoliko odbacujemo nultu hipotezu 							*/

DATA TALL;
	SET T_C1;
	SET T_C2;
	
	T1=TINV(0.995,&DF);
	T2=TINV(0.005,&DF);/* Kriticna vrijednost	*/
		TN=(M1_X-M2_X)/(SQRT((((&N1-1)*STD1_X**2+(&N2-1)*STD2_X**2)*(&N1+&N2))/((&N1+&N2-2)*&N1*&N2)));
		REJECTH0=((TN GE T1) OR (TN LE T2)) ;	/*	usporedba	*/
RUN;
%MEND TVALUE;

%tvalue(8,8);

proc print data=tall(obs=10); var delta sampleid tn rejecth0; run;
