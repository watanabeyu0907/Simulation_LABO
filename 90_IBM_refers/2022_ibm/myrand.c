static uint32_t xors_x = 123456789;
static uint32_t xors_y = 362436069;
static uint32_t xors_z = 521288629;
static uint32_t xors_w = 88675123;
	
double myrand()
{
	uint32_t tt = (xors_x^(xors_x<<11));
	
	xors_x  = xors_y;
	xors_y  = xors_z; 
	xors_z  = xors_w;
	xors_w ^= tt^(tt>>8)^(xors_w>>19);
	
	return (double)((xors_x+0.5)/4294967296.0 + xors_w) / 4294967296.0;	
	
}
	
double bmrand()
{
	
	return sqrt(-2.0*log(myrand()))*cos(8.0*atan(1.0)*myrand());	
	
}

