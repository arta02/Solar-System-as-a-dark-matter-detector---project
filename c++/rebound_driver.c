
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "rebound.h"
#define PI 3.141592653589793238462643383279502884

typedef 
struct {
    double G ;
    double initial_phase_rad ;
    double duration_yr ;
    double dt_yr ;
    double boundary_au ;
}Params;

typedef
struct {
    double time ;
    double mass ;
    double speed_kms ;
    double b ;
    double nominal_q ;
    double inc ;
    double node ;
    double periapsis ;
}Event;



unsigned short
read_params_file(Params *params, char *fname){
	FILE *fp = fopen(fname,"r");
	params->G=6.67e-11;
	if (fp!=NULL) {
		fclose(fp);
		return(1);
	}else{
		return(0);
	}

}

int
main(int argc, char **argv){
	unsigned short i;
	unsigned short status;
	Params params;
	status=read_params_file(&params,"core_cpp_params.txt");
	printf("hello rebound\n");
	printf("reading file gave back status %d \n",status);
	printf("and we know now that G = %g \n",params.G);
	printf("PI = %38.36f\n",(double)PI);
	printf("number of arguments: %i\n",argc);
	for (i=0;i<argc;i++){
		printf("argument number %d: %s\n",i,argv[i]);
	}

	return(1);
}
