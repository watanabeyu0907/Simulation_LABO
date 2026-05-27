void init_dia(dem_fnc *dem)
{
	int kk, ll;
	// int err;
	
	for(kk=0; kk<para.np+4; kk++){
		dem[kk].dd = para.Dp;
			// printf("dia = %lf\n", dem[kk].dd);		
		for(ll=0; ll<16; ll++){
			dem[kk].fn[ll] = 0.0;
			dem[kk].ft[ll] = 0.0;
			dem[kk].je[ll] = 0;
		}	
	}	
}
