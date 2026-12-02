options obs=100; /* cap input rows for the captured run */

/* mock cohort standing in for the analyst's private data (60 rows, deterministic) */
data stroke ;
	do unitno = 1 to 90 ;
		cerebrovasculardisease = (ranuni(11) < 0.3) ;
		sex = (ranuni(12) < 0.5) ;
		race_eth = 1 + floor(3 * ranuni(13)) ;
		age = 45 + floor(40 * ranuni(14)) ;
		peripheralarterialdisease = (ranuni(15) < 0.2) ;
		atrialfibrillation = (ranuni(16) < 0.25) ;
		anemia = (ranuni(17) < 0.3) ;
		multivessel = (ranuni(18) < 0.5) ;
		calcification = floor(3 * ranuni(19)) ;
		tt_death_1y = 10 + floor(355 * ranuni(21)) ;
		death_1y = (ranuni(22) < 0.2 + 0.1 * cerebrovasculardisease) ;
		tt_mi_1y = 10 + floor(355 * ranuni(23)) ;
		mi_1y = (ranuni(24) < 0.2) ;
		tt_cva_1y = 10 + floor(355 * ranuni(25)) ;
		cva_1y = (ranuni(26) < 0.15 + 0.15 * cerebrovasculardisease) ;
		output ;
	end ;
run ;

data cathlab_stoke ;
	set stroke ;
	if cerebrovasculardisease = 0 then strata = "Strata_1" ;
	else if cerebrovasculardisease = 1 then strata = "Strata_2" ;
	if death_1y = 1 or mi_1y = 1 or cva_1y = 1 then comp2_1y = 1 ;
	else comp2_1y = 0 ;
	tt_comp2_1y = MIN(tt_death_1y, tt_mi_1y, tt_cva_1y) ;
run ;
