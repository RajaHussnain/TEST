
/*=========================================================
 SCARP-LVAD2: UNIFIED INCIDENCE MACRO

 analysis=SEX:
   Figure 2.1 / Figure 2.2
   Overall + male + female

 analysis=REGION:
   Figure 3
   Six healthcare regions

 Poisson regression, population offset
 Model-standardized incidence per million adults
 Bootstrap 95% CI for adjusted estimates
=========================================================*/

%macro LVAD_INCIDENCE(
    cohort=,
    fig=,
    analysis=SEX,
    regionvar=,
    popdata=pop_cells,
    nboot=500,
    interaction=NO
);

%local mode predictors;

%let mode=%upcase(&analysis);

/* Validate analysis choice */

%if &mode ne SEX and &mode ne REGION %then %do;
    %put ERROR: analysis= must be SEX or REGION.;
    %return;
%end;

%if &mode=REGION and %length(%superq(regionvar))=0
    %then %do;
    %put ERROR: Specify regionvar= for REGION analysis.;
    %return;
%end;


/*---------------------------------------------------------
 STEP 1: SELECT COHORT AND ASSIGN AGE GROUP
---------------------------------------------------------*/

data lvad_cases;
    set ADSL;
    where &cohort=1;

    Year=year(BASELINE_DATE);

    length AgeGroup $5;

    if 18<=ALDER and ALDER<=49 then
        AgeGroup="18-49";
    else if 50<=ALDER and ALDER<=64 then
        AgeGroup="50-64";
    else if 65<=ALDER and ALDER<=81 then
        AgeGroup="65-81";
    else if ALDER>=82 then
        AgeGroup="82+";
    else AgeGroup="";

    %if &mode=REGION %then %do;
        Region=&regionvar;
    %end;
    %else %do;
        Region=1;
    %end;

    if Year not between 2016 and 2023 then delete;
    if Kon not in (1,2) then delete;
    if missing(AgeGroup) then delete;
    if missing(Region) then delete;

    keep LopNr Year Region Kon AgeGroup;
run;

proc sort data=lvad_cases nodupkey;
    by LopNr;
run;


/*---------------------------------------------------------
 STEP 2: CREATE INCIDENCE CELLS
---------------------------------------------------------*/

proc sql;
    create table case_cells as
    select Year, Region, Kon, AgeGroup,
           count(*) as Cases
    from lvad_cases
    group by Year, Region, Kon, AgeGroup;
quit;


/* Set the same region value for national analyses */

%if &mode=SEX %then %do;

    data population_input;
        set &popdata;
        Region=1;
    run;

%end;
%else %do;

    data population_input;
        set &popdata;
    run;

%end;


/* Keep all population cells, including zero-event cells */

proc sql;
    create table rate_cells as
    select a.Year,
           a.Region,
           a.Kon,
           a.AgeGroup,
           a.Population,
           coalesce(b.Cases,0) as Cases

    from population_input as a

    left join case_cells as b
      on a.Year=b.Year
     and a.Region=b.Region
     and a.Kon=b.Kon
     and a.AgeGroup=b.AgeGroup

    where a.Year between 2016 and 2023
      and a.Kon in (1,2)
      and a.Population>0

    order by a.Year,a.Region,a.Kon,a.AgeGroup;
quit;


/*---------------------------------------------------------
 STEP 3: CRUDE INCIDENCE
---------------------------------------------------------*/

data crude_input;
    set rate_cells;

    %if &mode=SEX %then %do;

        /* Overall */
        Panel=1;
        output;

        /* Male / female */
        Panel=Kon+1;
        output;

    %end;
    %else %do;

        /* One panel per region */
        Panel=Region;
        output;

    %end;
run;

proc sql;
    create table crude_counts as
    select Year, Panel,
           sum(Cases) as Cases,
           sum(Population) as Population
    from crude_input
    group by Year, Panel;
quit;


/* Exact Poisson confidence intervals */

data crude_rates;
    set crude_counts;

    length Type $12;
    Type="Crude";

    Incidence=Cases/Population*1000000;

    if Cases=0 then Lower95=0;
    else Lower95=
        0.5*cinv(0.025,2*Cases)
        /Population*1000000;

    Upper95=
        0.5*cinv(0.975,2*(Cases+1))
        /Population*1000000;

    keep Year Panel Type Incidence Lower95 Upper95;
run;


/*---------------------------------------------------------
 STEP 4: PREPARE POISSON MODEL
---------------------------------------------------------*/

/* Combine oldest age groups for model stability */

data poisson_source;
    set rate_cells;

    length AgeModel $5;

    if AgeGroup in ("18-49","50-64") then
        AgeModel=AgeGroup;
    else if AgeGroup in ("65-81","82+") then
        AgeModel="65+";
run;

proc sql;
    create table model_cells as
    select Year, Region, Kon, AgeModel,
           sum(Cases) as Cases,
           sum(Population) as Population
    from poisson_source
    group by Year, Region, Kon, AgeModel;
quit;

data model_cells;
    set model_cells;
    log_population=log(Population);
run;


/* Model specification */

%if &mode=SEX %then %do;
    %let predictors=Year Kon AgeModel;
%end;
%else %do;

    %if %upcase(&interaction)=YES %then %do;
        %let predictors=Year Region Year*Region Kon AgeModel;
    %end;
    %else %do;
        %let predictors=Year Region Kon AgeModel;
    %end;

%end;


/*---------------------------------------------------------
 STEP 5: FIT POISSON REGRESSION
---------------------------------------------------------*/

title "Poisson regression: Figure &fig";

proc genmod data=model_cells;

    class Year Region Kon AgeModel / param=ref;

    model Cases = &predictors /
        dist=poisson
        link=log
        offset=log_population
        type3;

    output out=poisson_pred pred=PredCount;
run;

title;


/*---------------------------------------------------------
 STEP 6: NATIONAL REFERENCE POPULATION

 Same pooled Swedish adult reference for all figures.
---------------------------------------------------------*/

data reference_source;
    set pop_cells;

    length AgeModel $5;

    if AgeGroup in ("18-49","50-64") then
        AgeModel=AgeGroup;
    else if AgeGroup in ("65-81","82+") then
        AgeModel="65+";
run;

proc sql;
    create table ref_age_sex as
    select Kon, AgeModel,
           sum(Population) as RefPop
    from reference_source
    group by Kon, AgeModel;

    create table ref_age as
    select AgeModel,
           sum(Population) as RefPop
    from reference_source
    group by AgeModel;
quit;

proc sql;
    create table weights_age_sex as
    select Kon, AgeModel,
           RefPop/sum(RefPop) as WOverall
    from ref_age_sex;

    create table weights_age as
    select AgeModel,
           RefPop/sum(RefPop) as WAge
    from ref_age;
quit;


/*---------------------------------------------------------
 STEP 7: MODEL-ADJUSTED INCIDENCE
---------------------------------------------------------*/

proc sql;
    create table pred_weighted as
    select a.*,
           b.WOverall,
           c.WAge

    from poisson_pred as a

    inner join weights_age_sex as b
      on a.Kon=b.Kon
     and a.AgeModel=b.AgeModel

    inner join weights_age as c
      on a.AgeModel=c.AgeModel;
quit;


data pred_contributions;
    set pred_weighted;

    CellRate=PredCount/Population*1000000;

    %if &mode=SEX %then %do;

        /* Overall: age- and sex-standardized */
        Panel=1;
        Contribution=CellRate*WOverall;
        output;

        /* Male/female: age-standardized */
        Panel=Kon+1;
        Contribution=CellRate*WAge;
        output;

    %end;
    %else %do;

        /* Regional: age- and sex-standardized */
        Panel=Region;
        Contribution=CellRate*WOverall;
        output;

    %end;

    keep Year Panel Contribution;
run;


proc sql;
    create table poisson_adjusted as
    select Year, Panel,
           sum(Contribution) as Incidence
    from pred_contributions
    group by Year, Panel;
quit;


/*---------------------------------------------------------
 STEP 8: PARAMETRIC BOOTSTRAP
---------------------------------------------------------*/

data bootstrap_data;

    call streaminit(20261126);

    do Replicate=1 to &nboot;

        do Obs=1 to NObs;

            set poisson_pred(
                keep=Year Region Kon AgeModel
                     Population log_population PredCount
            ) point=Obs nobs=NObs;

            Cases=rand("POISSON",PredCount);
            output;
        end;

    end;

    stop;
run;

proc sort data=bootstrap_data;
    by Replicate;
run;


/* Refit each bootstrap sample */

ods exclude all;

proc genmod data=bootstrap_data;
    by Replicate;

    class Year Region Kon AgeModel / param=ref;

    model Cases = &predictors /
        dist=poisson
        link=log
        offset=log_population;

    output out=bootstrap_pred pred=BootstrapCount;
run;

ods exclude none;


/* Apply standard population weights */

proc sql;
    create table bootstrap_weighted as
    select a.*,
           b.WOverall,
           c.WAge

    from bootstrap_pred as a

    inner join weights_age_sex as b
      on a.Kon=b.Kon
     and a.AgeModel=b.AgeModel

    inner join weights_age as c
      on a.AgeModel=c.AgeModel;
quit;


data bootstrap_contributions;
    set bootstrap_weighted;

    CellRate=BootstrapCount/Population*1000000;

    %if &mode=SEX %then %do;

        Panel=1;
        Contribution=CellRate*WOverall;
        output;

        Panel=Kon+1;
        Contribution=CellRate*WAge;
        output;

    %end;
    %else %do;

        Panel=Region;
        Contribution=CellRate*WOverall;
        output;

    %end;

    keep Replicate Year Panel Contribution;
run;


proc sql;
    create table bootstrap_adjusted as
    select Replicate, Year, Panel,
           sum(Contribution) as Incidence
    from bootstrap_contributions
    group by Replicate, Year, Panel;
quit;


/* Bootstrap percentile confidence intervals */

proc sort data=bootstrap_adjusted;
    by Panel Year;
run;

proc univariate data=bootstrap_adjusted noprint;
    by Panel Year;

    var Incidence;

    output out=bootstrap_ci
        pctlpts=2.5 97.5
        pctlpre=CI_
        pctlname=Lower95 Upper95;
run;


/*---------------------------------------------------------
 STEP 9: COMBINE RESULTS
---------------------------------------------------------*/

proc sort data=poisson_adjusted;
    by Panel Year;
run;

data adjusted_rates;
    merge poisson_adjusted bootstrap_ci;
    by Panel Year;

    length Type $12;
    Type="Adjusted";

    Lower95=CI_Lower95;
    Upper95=CI_Upper95;

    keep Year Panel Type Incidence Lower95 Upper95;
run;

data figure_data_&fig;
    set crude_rates adjusted_rates;

    format Incidence Lower95 Upper95 8.3;
run;


/* Wide plotting dataset */

proc sql;
    create table figure_plot_&fig as
    select a.Year,
           a.Panel,

           a.Incidence as CrudeRate,
           b.Incidence as AdjustedRate,
           b.Lower95 as AdjustedLower,
           b.Upper95 as AdjustedUpper

    from crude_rates as a

    inner join adjusted_rates as b
      on a.Year=b.Year
     and a.Panel=b.Panel

    order by a.Panel,a.Year;
quit;


/*---------------------------------------------------------
 STEP 10: CREATE FIGURE
---------------------------------------------------------*/

proc format;
    value sexpanel
        1="Overall"
        2="Male"
        3="Female";
run;

ods listing
    gpath="D:/APNC/SCARP-LVAD2/Output/"
    image_dpi=300;

ods graphics on /
    width=12in
    height=%sysfunc(ifc(&mode=REGION,8in,5in))
    imagefmt=png
    imagename="Figure_&fig._Poisson_Incidence";

title "Figure &fig.. Annual incidence of first LVAD implantation";

proc sgpanel data=figure_plot_&fig noautolegend;

    %if &mode=SEX %then %do;
        panelby Panel /
            columns=3
            novarname;
    %end;
    %else %do;
        panelby Panel /
            columns=3
            rows=2
            novarname;
    %end;

    /* Adjusted 95% confidence interval */
    band x=Year
         lower=AdjustedLower
         upper=AdjustedUpper /
         fillattrs=(color=CX396742)
         transparency=0.80;

    /* Crude: dashed blue */
    series x=Year y=CrudeRate /
        markers
        lineattrs=(
            color=CX175A92
            pattern=shortdash
            thickness=2
        )
        markerattrs=(
            color=CX175A92
            size=6
        )
        name="crude"
        legendlabel="Crude incidence";

    /* Adjusted: solid green */
    series x=Year y=AdjustedRate /
        markers
        lineattrs=(
            color=CX396742
            pattern=solid
            thickness=2.5
        )
        markerattrs=(
            color=CX396742
            size=6
        )
        name="adjusted"
        legendlabel="Poisson-adjusted incidence";

    colaxis label="Year"
        values=(2016 to 2023 by 1);

    rowaxis label="Incidence per million adults"
        min=0
        grid;

    keylegend "crude" "adjusted" /
        title=""
        position=bottom
        across=2;

    %if &mode=SEX %then %do;
        format Panel sexpanel.;
    %end;

run;

title;


/*---------------------------------------------------------
 STEP 11: DISPLAY RESULTS AND CHECKS
---------------------------------------------------------*/

title "Figure &fig.: Incidence estimates";

proc sort data=figure_data_&fig;
    by Panel Year Type;
run;

proc print data=figure_data_&fig noobs;
    var Panel Year Type
        Incidence Lower95 Upper95;
run;

title;


/* Verify number of bootstrap rows */

proc sql;
    select count(distinct Replicate) as NReplicates,
           count(*) as NBootstrapRates
    from bootstrap_adjusted;
quit;

%mend LVAD_INCIDENCE;
