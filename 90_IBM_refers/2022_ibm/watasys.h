// --------------------------------------------------
// 2021/02/01 Tomoaki Watamura @ Osaka UNIV.
// --------------------------------------------------



# include <stdio.h>
# include <stdlib.h>
# include <string.h>
# include <time.h>
# include <math.h>
# include <stdint.h>

# include <omp.h>

# define MAX(A, B) ((A)>(B) ? (A):(B))
# define MIN(A, B) ((A)<(B) ? (A):(B))
# define SGN(A) ((A)>0 ? (+1):(-1))

# define TRUE	1
# define FALSE	!TRUE

# define FLAG0   1
# define FLAG1   2
# define FLAG2   4
# define FLAG3   8
# define FLAG4  16
# define FLAG5  32
# define FLAG6  64
# define FLAG7 128


# define array1D(array, xx, type){				\
	array = (type *)calloc(xx, sizeof(type));	\
}

# define free1D(array, xx){		\
	free(array);				\
}

# define array2D(array, yy, xx, type){					\
	int jj;												\
	array = (type **)calloc(yy, sizeof(type *));		\
	for(jj=0; jj<yy; jj++){								\
		array[jj] = (type *)calloc(xx, sizeof(type));	\
	}													\
}

# define free2D(array, yy, xx){		\
	int jj;							\
	for(jj=0; jj<yy; jj++){			\
		free(array[jj]);			\
	}								\
	free(array);					\
}

# define array3D(array, zz, yy, xx, type){						\
	int jj, kk;													\
	array = (type ***)calloc(zz, sizeof(type **));				\
	for(kk=0; kk<zz; kk++){										\
		array[kk] = (type **)calloc(yy, sizeof(type *));		\
		for(jj=0; jj<yy; jj++){									\
			array[kk][jj] = (type *)calloc(xx, sizeof(type));	\
		}														\
	}															\
}

# define free3D(array, zz, yy, xx){	\
	int jj, kk;						\
	for(kk=0; kk<zz; kk++){			\
		for(jj=0; jj<yy; jj++){		\
			free(array[kk][jj]);	\
		}							\
		free(array[kk]);			\
	}								\
	free(array);					\
}


typedef struct{
	double lx;
	double ly;
	double lz;
	double wu;
	double ro;
	double mu;
	double Cr;
	double Ep;
	double Re;
	int nx;
	int ny;
	int nz;
	double dx;
	double dy;
	double dz;
	double dT;
	double cT;
	
	int cx;
	int cy;
	int cz;
	
	int np;
	double Dp;
	double Ds;
	double Da;
	double bt;
	float x0, x1;
	float y0, y1;
	float z0, z1;
	double sg;
	double kn, kt;
	double en, et;
	
	double idx;
	double idy;
	double idz;
	double idT;
	
	double icx;
	double icy;
	double icz;
}spec;

typedef struct{
	double xx;
	double yy;
}coord;

typedef struct{
	double xm;
	double xp;
	double ym;
	double yp;
	double cc;
	double ic;
}pois_fnc;

typedef struct{
	double r0;
	double rr;
	double pp;
	double ee;
	double ap;
	double ae;
}bicg_fnc;

typedef struct{
	double dd;
	int je[16];
	double fn[16];
	double ft[16];
}dem_fnc;

typedef struct{
	int first;
	int last;
}dem_cell;


extern spec para;

extern int st_num;
extern int fpsnum;
