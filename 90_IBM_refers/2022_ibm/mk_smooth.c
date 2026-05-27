double get_smmoth(double dis)
{
	double cc[20];
	double ans;
	
	cc[00] = +17.0/48.0+sqrt(3.0)*pi/108.0;
	cc[01] = +1.0/4.0;
	cc[02] = -1.0/4.0;
	cc[03] = +1.0/16.0;
	cc[04] = -sqrt(3.0)/12.0;
	cc[05] = +sqrt(3.0)/2.0;
	
	cc[10] = +55.0/48.0-sqrt(3.0)*pi/108.0;
	cc[11] = -13.0/12.0;
	cc[12] = +1.0/4.0;
	cc[13] = +1.0/48.0;
	cc[14] = +sqrt(3.0)/36.0;
	cc[15] = +sqrt(3.0)/2.0;
	

	if(fabs(dis) <= 1.0){
		ans = +cc[00]
			  +cc[01]*fabs(dis)
			  +cc[02]*dis*dis
			  +cc[03]*(1.0-2.0*fabs(dis))
			  *sqrt(-12.0*dis*dis+12.0*fabs(dis)+1.0)
			  +cc[04]
			  *asin(cc[05]*(2.0*fabs(dis)-1.0));
	}
	else if(fabs(dis) < 2.0){
		ans = +cc[10]
			  +cc[11]*fabs(dis)
			  +cc[12]*dis*dis
			  +cc[13]*(2.0*fabs(dis)-3.0)
			  *sqrt(-12.0*dis*dis+36.0*fabs(dis)-23.0)
			  +cc[14]
			  *asin(cc[15]*(2.0*fabs(dis)-3.0));
	}
	
	return ans;
	
}

// double get_smmoth(double dis)
// {
	// // double pi = 4.0*atan(1.0);
	// double cc[20];
	// double ans;
	
	// cc[ 0] = +3.0/8.0+pi/32.0;
	// cc[ 1] = -1.0/4.0;
	
	// cc[ 2] = +1.0/4.0;
	// cc[ 3] = +1.0/8.0;
	// cc[ 4] = -1.0/8.0;
	// cc[ 5] = -1.0/8.0;
	// cc[ 6] = +sqrt(2.0);
	
	// cc[ 7] = +17.0/16.0-pi/64.0;
	// cc[ 8] = -3.0/4.0;
	// cc[ 9] = +1.0/8.0;
	// cc[10] = +1.0/16.0;
	// cc[11] = -2.0/16.0;
	// cc[12] = +1.0/16.0;
	// cc[13] = +sqrt(2.0);
	

	// if(fabs(dis) < 0.5){
		// ans = +cc[ 0]
			  // +cc[ 1]*dis*dis;
	// }
	// else if(fabs(dis) < 1.5){
		// ans = +cc[ 2]
			  // +(cc[ 3]+cc[ 4]*fabs(dis))
			  // *sqrt(-2.0+8.0*fabs(dis)-4.0*dis*dis)
			  // +cc[ 5]
			  // *asin(cc[ 6]*(fabs(dis)-1.0));
	// }
	// else if(fabs(dis) < 2.5){
		// ans = +cc[ 7]
			  // +cc[ 8]*fabs(dis)
			  // +cc[ 9]*dis*dis
			  // +(cc[10]*fabs(dis)+cc[11])
			  // *sqrt(-14.0+16.0*fabs(dis)-4.0*dis*dis)
			  // +cc[12]
			  // *asin(cc[13]*(fabs(dis)-2.0));
	// }
	
	// return ans;
	
// }

void makesmooth(double **ss)
{
	int ii, jj;
	
	for(jj=0; jj<5; jj++){
	for(ii=0; ii<5; ii++){
		
		ss[jj][ii] = get_smmoth((double)(ii-2))
					*get_smmoth((double)(jj-2));
					
	}
	}
	
}
