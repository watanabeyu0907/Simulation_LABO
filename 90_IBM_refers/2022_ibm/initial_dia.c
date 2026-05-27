void initial_dia(dem_fnc *dem)
{
	int kk, ll;
	int err;
	
	
	para.Da = 0.0;
	
	for(kk=0; kk<para.np+4; kk++){
		err = 1;
		while(err == 1){
			dem[kk].dd = para.Dp*(1.0+para.Ds/3.0*bmrand());
			// printf("dia = %lf\n", dem[kk].dd);
			if(dem[kk].dd > para.Dp*(1.0-para.Ds)
			&& dem[kk].dd < para.Dp*(1.0+para.Ds)){
				err = 0;
			}
		}
		if(kk<para.np)
			para.Da += 0.25*pi*pow(dem[kk].dd, 2.0);
		
		for(ll=0; ll<16; ll++){
			dem[kk].fn[ll] = 0.0;
			dem[kk].ft[ll] = 0.0;
			dem[kk].je[ll] = 0;
		}
		
	}
	
	para.Da /= para.lx*para.ly;
	printf("alp = %lf\n",para.Da);
	
}
