/*
					  THE TERRAIN EVOLUTION SIMULATOR v 1.16à
								  by Michael Werneburg


 This program develops a model terrain surface through the use of a fractal (self-similar at all scales) framework.  It also
then models the pattern of drainage which would develop on that surface, and simulates the effects of the flowing water on the
terrain surface.  This results in an evolution of the terrain surface.
	This evolution is enacted through the use of two erosional procedures, one of which accounts for the combined effects of
overland flow and rilling, the other which accounts for the effects of channel erosion.  The first of these is a function of
surface slope and slope length, while the second is a function of slope and runoff.  The equations on which the coded
implementations are based may be found in the accompanying text.
	The modelling process involves an artificial terrain 127 x 127 elements in size.  For reasons of accuracy with regards to
stream modelling (see text), the ground dimensions of these positions has been set to 10 metres by 10 metres, resulting in an
array position ground area of 100mý.  If the ground scale is to represent real values, then the elveation values used in the model
must also represent measurable real values.  The scale of the vertical range was determined by calculating the average slope found
by establishing a sound range of values which could be consistently modelled using an integer data structure to hold elevation
values.
	This was accomplished as follows.  The integer data type meant that elevation values could range from -32535 to 32535.  It
was deemed that a greater range in elevation was desirable as a greater vertical range would result in a finer measurement of real
elevation values: this finer measurement was imperative as the rates of denudation were in the order of a few millimetres per
year.  Since the model used to create the terrain elevation values was stochastic, the range of values thus created could not be
known until a number of runs offered a good estimate (although this could be roughly controlled by setting the vertical range of
possible values for each random generation.
	The ability to control the results of the vertical scale generation was used with the goal of achieving an average local
slope of 4ø throughout the terrain model.  The value of 4ø was judged as a reasonable approximation of global average slope.
	Through the fiddling of the vertical range generation to result in an average slope of 4ø, a real elevation value of  1 mm
could be assigned to each vertical unit.  This vertical value, described hereafter as the Terrain evolution simulator (TES) scale,
means that a range of real elevations of 50 metres is possible.
	The process by which the evolution model was implemented is discussed below, at the head of the declartions of those
functions which implement each step.
	It should be noted, for the ease of reading certain portions of the following code, that the large quantitity of computer
memory required by the numerous data structures involved in this procedure mean that the normal type of data structure, the array
- which uses memory locations specifically allocated by the executable program - require too much memory space at the 127 x 127
size demanded.  This means that the intuitive notation used by the C array structure, such that the position (X, Y) of the array
"terrain" would be denoted "terrain[X][Y]" is absent.
	Instead, such a position is now denoted in the more complicated data structures used here as "terrain[((X * 127) + Y)]".
This reflects the difference in actual data use between array and "dynamic memory"; in the array, the data may be accessed by as
many dimensional identifiers as desired - in dynamic memory allocation, each memory position is one of a sequence in a
non-demensional chunk of memory space.  This difference is outlined here primarily for the use of the reader: the difference makes
no change in the operation of the program save that the allowable size of the model is greatly enhanced.  Throughout the
documentation, these dynamically allocated memory blocks are referred to as arrays since they are depicted as such on the screen,
and are treated that way in the code.
*/

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//    The following inclusions compile standard C library headers.

#include <stdio.h>
#include <graphics.h>
#include <time.h>
#include <stdlib.h>
#include <alloc.h>
#include <math.h>

// The following functions are described in the code below where they are defined.

void   run_bgi(),
	 intro(),
	 terrain_gen(),
	 terrain_rec(),
	 erode(),
	 draw();
int   vari8(),
	 initialize(),
	 values_gen(),
	 get_terrain(),
	 smooth_4stats();

unsigned char huge *f_model;  // The use of these data structures is outlined below
unsigned char huge *river_a;

int huge *terrain;
int huge *delta_z;
int huge *entrain;
unsigned int    X,      // The X position within the arrays.
			 Y;      // The Y position within the arrays.
unsigned char     ask=1,   // holder for command-line driven request for no DEM output.
			 rivers=1;
int         highcount = -32000,  // This is used to determine the highest terrain elevation.
			 lowcount = 32000;   // This is used to determine the lowest terrain elevation.
long         avecount;      // This is a holder for average slope and elevation values.

char				A,						// These four variables are used as limits for windowing procedures which are performed during
					B,						// smoothing, slope calculation, aspect generation, and watershed calculation.
					C,
					D,
					D_type = 'O',		// holder for data type recorded to and read from Idrisi DEMs on disk
					noise,      		// holder for user key hits, so they're out of the way
			 output_h[30],    		// string for output of highest elevation, slope values
			 output_a[30],    		// string for output of average elevation, slope values
			 output_l[30];    		// string for output of lowest elevation, slope values
float        hold_v;       		// holder for output values.

////////////////////////////////////////MAIN()//FUNCTION//////////////////////////////////////////////////////////////////////////
/*    This function calls the others in order of operation.  It first initializes the arrays f_model[] and terrain[] through the
initialize() function.  It then initiates the graphics mode in run_bgi(), and generates the fractal surface and terrain model with
the terrain_gen() function.  These models are simultaneously drawn to screen.  Following this, the terrain model is smoothed
within the smooth_4stats() function (the name of this function comes from its output of the elevation high, low, and average
values).  The slope/aspect generation function values_gen() is then performed to create arrays holding the slope and aspect values
at each point in the model.  The initial watershed generation function river_gen() is then performed; the model is now ready for
the erosion simulation.  This simulation is carried out through the use of the erode() function.  Then the graphics mode is exited
and the user is alerted to the completion of the program. */

void main(int argc, char *argv[])
{
char yesno;
clrscr();
textcolor(12);
printf("\t\t\t");cprintf("THE TERRAIN EVOLUTION SIMULATOR");printf ("\n");
printf("\t\t\t");cprintf("      by Michael Werneburg");printf ("\n\n");


/* These next few lines determine whether the user wishes to view the optional introduction, export the generated terrain models
at various stages throughout the program) to Idrisi-format DEMs, or display rivers during the drawing of the terrain model to
screen. */

for (yesno = 1; yesno < 5; yesno++)
 {
 if (argv[argc-yesno][0] == ':')   intro();
 if (argv[argc-yesno][0] == '-')
	{
	if (argv[argc-yesno][1] == 'o') ask = 0;
	else if (argv[argc-yesno][1] == 'r') rivers = 0;
	}
 }

textcolor(15);
cprintf("You may load an Idrisi-generated Digital Elevation Model into the simulator.\n\r");
cprintf("This file must be of dimensions 127 x 127, it must be in ASCII format, and\n\r");
cprintf("must be of integer or byte data types.  Do you wish to load a 127 x 127 DEM\n\r");
cprintf("for simulation?[y/n]:_\b");
textcolor(8);
yesno = getche();
textcolor(15);

/* The following if statement determines the course of the program as defined by the user's wish to read in a DEM created by the
Idrisi GIS.  If the result is that a DEM is desired, the lone function get_terrain() are called.  Otherwise, the other set
(run_bgi(), terrain_gen(), smooth_4stats(), and values_gen()) are run.  These two courses reflect the two possible paths in est-
ablishing the terrain model and the evolution process: in the first case, values are read from the DEM, and the slope, aspect,
and watershed values are calculated from that; in the second case, the fractal modelling network (see text) is first built, then
the terrain model is built upon that, and lastly, the slope, aspect, and watershed values are derived.  In either case the init-
ialize() function is enacted first, and the values_gen() and erode() functions, which determine the slope, aspect, and watershed
arrays in the first case, and perform the actual erosion simulation in thesecond.  The final function calls (closegraph() and the
farfree() functions) do the necessary wrap-up, first returning to text mode, then closing the dynamically allocated memory blocks
used in the simulator.*/

initialize();            // This is the call for the initialize() function defined below.
if (yesno == 'y' || yesno == 'Y')
	get_terrain();          // this is the call for the get_terrain() function defined below.
else
	{
	run_bgi();           // this is the call for the run_bgi() function defined below.
	terrain_gen();          // this is the call for the terrain_gen() function defined below.
	smooth_4stats();        // this is the call for the smooth_4stats() function defined below
	}
values_gen(1);          // this is the call for the values_gen() function defined below.
erode();              // this is the call for the erode() function, defined below.
closegraph();

farfree(f_model);
farfree(terrain);
farfree(river_a);
farfree(delta_z);
farfree(entrain);
}

/////////////////////////////////////////INTRO()//FUNCTION////////////////////////////////////////////////////////////////////////
/* This function describes the workings of the program to the user, after the user runs the terrain evolution simulator with the
command "t_ev_sim :".
*/

void intro()
{
textcolor(15);
cprintf("This program models the effects of erosion by surface water on a terrain com-\n\r");
cprintf("posed of unconsolidated material.  The terrain model used may be derived in\n\r");
cprintf("one of two ways.  The first method is to allow the program to create one using\n\r");
cprintf("a pseudo-fractal method.  While this method results in realistic terrains, the\n\r");
cprintf("second method allows for the use of real elevation values, as imported from an\n\r");
cprintf("`Idrisi' Digital Elevation Model (DEM).  In either case, the array size is\n\r");
cprintf("limited in size to 127 by 127 positions.\n\r");
cprintf("For the sake of relating the model to ground distances, the array positions\n\r");
cprintf("have been assigned the ground width of 10m on a side, giving an area for each\n\r");
cprintf("array position of 100mý.  The vertical scale of units has been set to 1 milli-\n\r");
cprintf("metre per unit.  These values have been translated to metres for the legends\n\r");
cprintf("which explain the terrain images displayed during the program's course.\n\r");
cprintf("Erosion of the terrain surface is calculated for a number of processes which\n\r");
cprintf("occur under real conditions.  These processes are those of wash, rill, and\n\r");
cprintf("channel erosion.  Wash and rill erosion occur due to the runoff of the excess\n\r");
cprintf("rainfall which cannot be absorbed by the soil or lost due to evaporation.\n\r");
cprintf("For this model, the amount of runoff was set at 400mm/year, a rate reflecting\n\r");
cprintf("half of the yearly precipitation rate in Niagara.  The 50% runoff value was\n\r");
cprintf("chosen as representative of a grass cover.  The equation used to calculate\n\r");
cprintf("the combined effects of wash and rill erosion is ë = ((tanà)^1.4 * L^0.6)/10,\n\r");
cprintf("where ë is removal rate in mm/y/100mý section, à is angle of slope, and L is\n\r");
printf("\t\t\tpress any key to continue");
noise = getch();
cprintf("\rthe length of slope, which is 10m.               \n\r");
cprintf("The second erosion process modelled is channel erosion, which is calculated\n\r");
cprintf("for positions in the terrain surface with a watershed value of 1000mý or\n\r");
cprintf("larger.  This value was chosen as to reflect a degree of organization of\n\r");
cprintf("flow into gullies and channels.  Unlike the wash/rill erosion, which occurs\n\r");
cprintf("primarily on slopes, this type of erosion occurs to the largest extent on\n\r");
cprintf("the places where flowing water gathers - such as valley and depressions.\n\r");
cprintf("The equation used to calculate this type of erosion is :\n\r");
cprintf("ë = a * W * A * bR * tanà, where ë is erosion rate in mm/y/100mý, a is an\n\r");
cprintf("erosion coefficient equal to 1/40000 mm/mm * mý, W is number of array units in\n\r");
cprintf("the watershed, A is the area of each array unit (100mý), b is the runoff co-\n\r");
cprintf("efficient (0.5), R is annual rainfall (800mm/y), and à is angle of slope.\n\r");
cprintf("The material removed due to erosion must go somewhere.  The material removed\n\r");
cprintf("due to rill and wash is delivered during the same year's iteration to the\n\r");
cprintf("position downhill of each eroded position, while the material eroded due to\n\r");
cprintf("channel erosion is delivered to the low point into which the stream eventually\n\r");
cprintf("flows, also during the same year.  Modifying both the rates of erosion and\n\r");
cprintf("subsequent deposition are the rules that a) no point may be eroded below the\n\r");
cprintf("elevation of its lowest neighbour, as running water will not appreciably carry\n\r");
cprintf("material uphill out of local lows; and b) deposition will not occur above the\n\r");
cprintf("elevation of the lowest neighbour, as material would be carried elsewhere upon\n\r");
printf("\t\t\tpress any key to continue");
noise = getch();
cprintf("\rsuch an occurrence.\n\r");
cprintf("During the evolution of the terrain, note the generalization of drainage as\n\r");
cprintf("small watersheds combine through stream capture and the sedimentation of local\n\r");
cprintf("declivities.  This can result in a terrain with many small watersheds and short\r");
cprintf("streams evolving into one with only a handful of watersheds and streams which\n\r");
cprintf("cross the terrain model.  Also note that the formation of ponds and lakes has\n\r");
cprintf("been left out of this simulation to show the effects of the surface.  The\n\r");
cprintf("locations of ponds may be estimated by combining neighbouring points of depos-\n\r");
cprintf("ition (marked by a blue square on the terrain image) of similar elevation.\n\n\r");
textcolor(12);
cprintf("        -----USAGE OF THE TERRAIN EVOLUTION SIMULATOR COMMAND LINE-----\r\n\n");
textcolor(15);
cprintf("TO RUN THE TERRAIN SEVOLUTION SIMULATOR WITHOUT FRILLS, TYPE \"");
textcolor(11);
	cprintf("t_ev_sim");
textcolor(15);
	cprintf("\".\n\rTO SHOW THIS MESSAGE, TYPE \"");
textcolor(11);
	cprintf ("t_ev_sim :");
textcolor(15);
	cprintf ("\" AT THE PROMPT.\n\r");
	cprintf("IF YOU'D LIKE THE OPTION OF EXPORTING TO DEM, TYPE \"");
textcolor(11);
	cprintf ("t_ev_sim -o");
textcolor(15);
	cprintf ("\" AT THE PROMPT.\n\r");
	cprintf ("TO SUPRESS RIVERS DURING TERRAIN DRAWS, TYPE \"");
textcolor(11);
	cprintf ("t_ev_sim -o");
textcolor(15);
	cprintf ("\" AT THE PROMPT.\n\r");
	cprintf ("Note: you may use any arguments together");
printf("\n\t\t\tpress any key to continue");
noise = getch();
clrscr();
}

////////////////////////////////////GET_TERRAIN()//FUNCTION/////////////////////////////////////////////////////////////////////
/*     This function reads the terrain() array from a user-designated Idrisi DEM file.  It works through prompting for DEM file
name (which may be entered with or without .img extension), and ensuring that the file exists.  It then opens the .img file, and
reads in all of the values, assigning them to positions within the terrain[] array.  THIS ONLY WORKS WITH 127 x 127 DEMs!  Future
versions will hopefully be able to incorporate larger DEM files, and take into account different horizontal and vertical scales.
For now, all DEMs are assumed to be of 10m x 10m ground scale per position.  Elevation values within the DEM are scaled over the
whole range of possible TES elevation values (approximately -25000 to +25000).  This is accomplished through calculating the range
of elevation values in the DEM, and multiplying each elevation value in the DEM by a scaling value which extends this range over
the TES elevation range.
*/

int get_terrain()
{
char was_gen_TES=0;	// This varibale stores a flag determining whether the DEM on disk was generated by the TES!
int	v_read,
		fileL = 32000,  // This integer is used to hold the lowest value read in from the file
	  fileH = -32000;  // This integer is used to hold the highest value read in from the file
float  d_elev,     // This variable is used to hold the range of elevation values read from the file
	 scale_elev;    // This variable is used to hold the scaling value used in deriving TES elevation values
FILE   *fp;       // This is data type required for pointing to open files
int huge *in_terr;

/* The following do-while loop asks for a valid input file name until one is succesfully found. */
do {
	cprintf ("\n\r\n\rPlease specify the DEM file name with no file extension\n\r");
	cprintf ("      :___________________________\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b");

	scanf("%s%*c", &output_h);		// This use of output_h is to hold the input file name

	if (!strcmp(output_h, "QUIT") || !strcmp(output_h, "quit"))
		abort();
	strcpy(output_a, output_h);
	if (!(strchr(output_a, '.')))		// this line checks for an extension in the file name entered
		strcat(output_a, ".doc");		// if no extension was entered, the .doc extension is added to the filename
	fp = fopen(output_a, "r");
	if (fp == NULL)
		printf ("\n\tThere is no such file!  Type QUIT to abort program.\n");
	else
		{
		do	{
			fscanf (fp, "%s", &output_l);
			if (strchr(output_l,'ù'))
				was_gen_TES = 1;
			}	while (strcmp(output_l, "binary") && strcmp(output_l, "ascii"));

		if (strchr(output_l, 'b') == NULL)	D_type = 'A';
		else D_type = 'B';
		fclose(fp);

		strcpy(output_a, output_h);
		if (!(strchr(output_a, '.')))
			strcat(output_a, ".img");

		if (D_type == 'A')
			fp = fopen(output_a, "r");
		else
			fp = fopen(output_a, "rb");
		}
	}    while (fp == NULL);

run_bgi();  // This is call to the function run_bgi(), described below

/* The following lines read in the values from the specified file on disk.  These are then converted to TES elevation values and
stored in the terrain[] array according to the data model indicated above. */

if (D_type == 'A')
	{
	for (X = 0; X < 127; X++)
		{
		for (Y = 0; Y < 127; Y++)
			{
			fscanf (fp, "%d", &terrain[(Y*127)+X]);
			if (terrain[(Y*127)+X] < fileL)
				fileL = terrain[(Y*127)+X];
			if (terrain[(Y*127)+X] > fileH)
				fileH = terrain[(Y*127)+X];
			}
		}
	}

else
	{
	in_terr = (int huge*) farcalloc(16129, 2);
	if (in_terr == NULL)
		{
		printf("error creating in_terr array - insufficient memory!\n");
		return(0);
		}

	fread (in_terr, 2, 16129, fp);
	for (X = 0; X < 127; X++)
		{
		for (Y = 0; Y < 127; Y++)
			{
			terrain[(X*127)+Y] = in_terr[(Y*127)+X];
			if (terrain[(X*127)+Y] < fileL)
				fileL = terrain[(X*127)+Y];
			if (terrain[(X*127)+Y] > fileH)
				fileH = terrain[(X*127)+Y];
			}
		}
	farfree(in_terr);
	}

// The range of elevation values within the DEM is calculated here.

d_elev = fileH - fileL;
scale_elev = 48000.0 / d_elev; // The scaling value is calculated by dividing 48000 (just less than the full 50000) by the       range
					 // of DEM elevations.

// The following lines convert the values read into the terrain[] array to TES values.

for (X = 0; X< 127; X++)
	{
	for (Y = 0; Y < 127; Y++)
		{
		if (!was_gen_TES)
			terrain[(X*127)+Y] = -24990 + (scale_elev * (terrain[(X*127)+Y] - fileL));
		draw(X,Y,(int)((terrain[(X*127)+Y]/3600.0) + 7.444));
		if (terrain[(X*127)+Y] < lowcount)
			lowcount = terrain[(X*127)+Y];
		else if (terrain[(X*127)+Y] > highcount)
			highcount = terrain[(X*127)+Y];
		avecount += terrain[(X*127)+Y];
		}
	}
setcolor(13);
 outtextxy (getmaxx()/2, getmaxy()-15, "DEM read");
 outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");

// The following code draws the legend to the screen (to go along with the terrain model).

setcolor(14);
bar(0,47,120,300);
rectangle(0,47,120,300);
settextjustify(2,1);
draw (-8, 13, 0);  draw(-8, 14, 0);  outtextxy(95,91,"0.0 -  3.6");
draw (-7, 13, 0);  draw(-7, 14, 0);
draw (-8, 18, 1);  draw(-8, 19, 1);  outtextxy(95,106,"3.6 -  7.1");
draw (-7, 18, 1);  draw(-7, 19, 1);
draw (-8, 23, 2);  draw(-8, 24, 2);  outtextxy(95,121,"7.1 - 10.7");
draw (-7, 23, 2);  draw(-7, 24, 2);
draw (-8, 28, 3);  draw(-7, 28, 3);  outtextxy(95,136,"10.7 - 14.3");
draw (-8, 29, 3);  draw(-7, 29, 3);
draw (-8, 33, 4);  draw(-7, 33, 4);  outtextxy(95,151,"14.3 - 17.9");
draw (-8, 34, 4);  draw(-7, 34, 4);
draw (-8, 38, 5);  draw(-7, 38, 5);  outtextxy(95,166,"17.9 - 21.4");
draw (-8, 39, 5);  draw(-7, 39, 5);
draw (-8, 43, 6);  draw(-7, 43, 6);  outtextxy(95,181,"21.4 - 25.0");
draw (-8, 44, 6);  draw(-7, 44, 6);
draw (-8, 48, 7);  draw(-7, 48, 7);  outtextxy(95,196,"25.0 - 28.6");
draw (-8, 49, 7);  draw(-7, 49, 7);
draw (-8, 53, 8);  draw(-7, 53, 8);  outtextxy(95,211,"28.6 - 32.1");
draw (-8, 54, 8);  draw(-7, 54, 8);
draw (-8, 58, 9);  draw(-7, 58, 9);  outtextxy(95,226,"32.1 - 35.7");
draw (-8, 59, 9);  draw(-7, 59, 9);
draw (-8, 63, 10); draw(-7, 63, 10);   outtextxy(95,241,"35.7 - 39.3");
draw (-8, 64, 10); draw(-7, 64, 10);
draw (-8, 68, 11); draw(-7, 68, 11);   outtextxy(95,256,"39.3 - 42.9");
draw (-8, 69, 11); draw(-7, 69, 11);
draw (-8, 73, 12); draw(-7, 73, 12);   outtextxy(95,271,"42.9 - 46.4");
draw (-8, 74, 12); draw(-7, 74, 12);
draw (-8, 78, 13); draw(-8, 79, 13);   outtextxy(95,286,"46.4 - 50.0");
draw (-7, 78, 13); draw(-7, 79, 13);

settextjustify(1,1);
 outtextxy(61, 59, "LEGEND");
 outtextxy(61, 69, "elevation (m)");


// The following lines output the highest, average, and lowest elevation values.

hold_v = ((highcount/1000.0) + 25.0);
sprintf (output_h, "Highest elevation %.1f m", hold_v);
outtextxy (getmaxx()/2, 15, output_h);

hold_v = (avecount / 16129000.0) + 25.0;
sprintf (output_a, "Average elevation %.1f m", hold_v);
outtextxy (getmaxx()/2, 25, output_a);

hold_v = ((lowcount/1000.0) + 25.0);
sprintf (output_l, "Lowest elevation %.1f m", hold_v);
outtextxy (getmaxx()/2, 35, output_l);

setfillstyle(1,0);
noise = getch();
setcolor(0);
bar (200, 0, 450, 45);
 outtextxy (getmaxx()/2, getmaxy()-15, "DEM read");
 outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
setcolor(13);
 outtextxy (getmaxx()/2, getmaxy()-5, "Now generating aspect and slope values");

return(1);
}

/////////////////////////////////////INITIALIZE()//FUNCTION///////////////////////////////////////////////////////////////////////
/* This function initializes the arrays f_model[] and terrain[].  These arrays are used to hold the fractal modelling network and
terrain elevation values, respectively.  The first array is set to 15 for all points, and the second to 0.  The reasoning for this
is as follows.
The function which follows initialize() - terrain_gen() - hunts the array f_model[] for zero values in its first pass.  As there
are none but that at the point (63,63) (assigned in the second last line of the function), only that position is selected in the
first iteration of the function.  The terrain[] array is set to 0 so that all points in the array have no elevation value at the
outset of the terrain_gen() function.
*/

int initialize()
{
int array_place;                   // set memory block size to 127 by 127
f_model = (unsigned char huge*) farcalloc(16129, 1);
if (f_model == NULL)
	{
	printf("error creating f_model array - insufficient memory!\n");
	return(0);
	}

terrain = (int huge*) farcalloc(16129, 2);
if (terrain == NULL)
	{
	printf("error creating terrain array - insufficient memory!\n");
	return(0);
	}

for(array_place = 0; array_place < 16129; array_place++)
	{
	f_model[array_place] = 15;
	terrain[array_place] = 0;
	}

f_model [(63*127)+63] = 0;		// assigns a zero to (63,63)
return(1);                          // This line indicates to main() that the function worked.
}


//////////////////////////////////////RUN_BGI()//FUNCTION////////////////////////////////////////////////////////////////////////
/*   This function adds the graphics support code supplied by Borland with Turbo C into the program during compilation.  The only
parts which are performed after compilation are the assignment of increasingly "white" shades of grey to the palette colours 0
through 13, the lightest cyan to palette colour 14, and bright red to palette colour 15.  These colours are used to shade the
terrain model (when drawn to screen) hypsometrically (the greys), to draw rivers (cyan), and the legend, borders, and other
features (red). */

void run_bgi()
{
int gdriver = DETECT, gmode;
struct palettetype pal;
registerbgidriver(EGAVGA_driver);
initgraph(&gdriver, &gmode, "");
getpalette(&pal);
settextjustify(1,1);

// the next two lines assign the shades of grey to the palette.

for (gmode=0; gmode<14; gmode++)
	setrgbpalette(pal.colors[gmode], gmode*4, gmode*4, gmode*4);

setrgbpalette(pal.colors[14], 0, 63, 63);  // cyan
setrgbpalette(pal.colors[15], 63, 0, 0);   // red
delay(500);
setcolor(15);
rectangle(127, 47, 511, 431);        // A rectangle is drawn around the model on the screen.
}

//////////////////////////////////TERRAIN_GEN()//FUNCTION////////////////////////////////////////////////////////////////////////
/*      The following block of nested for loops generates the fractal terrain.  This is accomplished through searching the
f_model[] array for a value equal to one less than the count of the iteration.  That is, on the first pass (where the iteration
counter "iter8") is equal to one, the array is searched for positions with the value 0.  In this manner the position (63, 63) is
found during the fisrt iteration.  In the following iterations - indicated with an "iter8" value of 2 through 6 - values in the
f_model[] array of 1 through 5 are hunted.  With the discovery of the positions containing the proper iteration value(s), eight
surrounding points in the array are assigned an iteration value equal to iter8.  This indicates that these points are of the next
lesser heirarchy in the f_model[] array, and will each be searched for in the next iteration.  The position of these eight points
in the array is determined in the repetitive code beginning at "LOOP LINE 13".  The scale "D_xy", determined in lines 3 through 8
depending on the iteration, is used to determine the X and Y distances from the active central position (in each iteration) which
the new points to be placed will take.  In the first iteration, therefore, "D_xy" is assigned the value 32, and points (31, 31),
(31, 63), (31, 94), (94, 63), (94, 94), (63, 94), (31, 94), and (31, 63) are found from the current central point of (63, 63). In
the second iteration, the eight points surrounding each of these first eight positions are assigned with the D_xy value of 16,
assigned in LOOP LINE 4.  Since a number of these points overlap, only 40 positions are determined in iteration two, instead of
the 64 expected (from 8 first-iteration points * 8 second iteration points).  This goes on until the fifth generation, at which
point the scale value is one, and all positions in the array are determined.  As each of the new positions are found, an elevation
value is calculated for that position.  This elevation value is derived by adding or subtracting a number randomly generated for
the new position to the elevation value stored in the point of higher heirarchy from which the new point's coordinates were found.
In this fashion, all elevation values across the entire terrain[] array are ultimately derived from the value of 0 (which is equal
to a real elevation of 25 m, being 25000 mm above the zero elevation at -25000 in TES units) seeded at (63, 63).  For each random
number generation, the range of possible values is determined by the current iteration, as an argument passed to the vari8()
function listed below.  For the first iteration, the range of values is -22400 to 22400; for the second it is -11200 to 11200, and
so on, until in the final iteration the vertical range is -700 to 700.  This halving of vertical range with every iteration is in
keeping with the halving of the horizontal distance involved in the derivation of the new points' array positions.  Lastly, it was
realized that the three positions with a lesser Y value, as well the two positions with a lesser X value than the central position
in each iteration following the first may have already been determined by a previous interpolation of the same iteration.
This is possible due to the overlap of points based on the scaling system.  To demonstrate, the three positions (31, 47), (47,
47), and (47, 63) found in the second iteration share as a common third-iteration "offspring" position the point (39, 55).  An
elevation value for this point will be first assigned as the value of (31, 47) +/- a random value between -11200 and 11200.  It
will then be overwritten when the program re-evaluates it as the value of (47, 47) +/- ó 11200, and again when the points around
(47, 63) are determined.  This problem gets worse in frequency with every iteration.  To counteract this problem without creating
as many as four more memory-swallowing arrays of 127 x 127 two-byte arrays, part of the code below checks first for a pre-existing
value for each new position; it is for this reason that the terrain[] array was first set to zero for all points.
If a non-zero value is found, it averages the elevation value it was going to assign (as found by the process described above)
with the pre-existing value.  This means that the value found from the (31, 47) position would be averaged with that found from
(47, 47).  This averaged value would then be averaged with that found from (63, 47), putting an unfortunate but inescapable weight
on the last value.
The procedure of averaging outlined above was the most realistic one found in creating a model by which each point could be traced
in genesis to a nearby base point.
*/

void terrain_gen()
{
int rnd_value, // holder of randomly generated numbers
	D_xy=1,   // the scale of X and Y change with every iteration, defined as 32 divided by 2 to the power of iter8
	iter8;   // counter of iterations in generation of f_model[] array

randomize();   // this function initializes the random # generation routine for use.
setcolor(13);
outtextxy(getmaxx()/2, getmaxy()-15, "Generating fractal modelling framework");

for (iter8 = 1; iter8 < 7; iter8++)          // LOOP LINE 1
 {
 if (iter8 == 1)         D_xy = 32;        // LOOP LINE 3
 else if (iter8 == 2)    D_xy = 16;
 else if (iter8 == 3)    D_xy = 8;
 else if (iter8 == 4)    D_xy = 4;
 else if (iter8 == 5)    D_xy = 2;
 else if (iter8 == 6)    D_xy = 1;         // LOOP LINE 8

 for (X = 0; X < 127; X++)             // LOOP LINE 9
	{
	for (Y = 0; Y < 127; Y++)            // LOOP LINE 11
	 {
	 if ((f_model [(X*127)+Y]) == (iter8 - 1))   // LOOP LINE 13
		{

/* These lines assign four of the eight f_model[] heirarchy values found in each iteration, for those positions diagonally
surrounding the central points found with each iteration. */

		f_model [((X-D_xy)*127)+(Y-D_xy)] = iter8;
		f_model [((X+D_xy)*127)+(Y-D_xy)] = iter8;
		f_model [((X-D_xy)*127)+(Y+D_xy)] = iter8;
		f_model [((X+D_xy)*127)+(Y+D_xy)] = iter8;

// These lines create the elevation values at each of the four positions for which f_model[] values were found above.  Note
// that only the position to the lower-right of the current active central position is not checked for pre-existing value.
// This is because no other point of the same heirarchy could have already resulted in the assignment of an elevation value
// to that point.

		terrain [((X+D_xy)*127)+Y+D_xy] = vari8(iter8,X,Y);

		if (terrain[((X-D_xy)*127)+(Y-D_xy)])
			terrain [((X-D_xy)*127)+(Y-D_xy)] = (vari8(iter8,X,Y)/2 +(terrain[((X-D_xy)*127) + (Y-D_xy)])/2);
		else
			terrain [((X-D_xy)*127)+(Y-D_xy)] = vari8(iter8,X,Y);

		if (terrain[((X+D_xy)*127)+(Y-D_xy)])
			terrain [((X+D_xy)*127)+(Y-D_xy)] = (vari8(iter8,X,Y)/2 +(terrain[((X+D_xy)*127) + (Y-D_xy)])/2);
		else
			terrain [((X+D_xy)*127)+(Y-D_xy)] = vari8(iter8,X,Y);

		if (terrain[((X-D_xy)*127)+(Y+D_xy)])
			terrain [((X-D_xy)*127)+(Y+D_xy)] = (vari8(iter8,X,Y)/2 +(terrain[((X-D_xy)*127) + (Y+D_xy)])/2);
		else
			terrain [((X-D_xy)*127)+(Y+D_xy)] = vari8(iter8,X,Y);

// The following lines assign the f_model[] values to points in the array which are of a distance set by D_xy and in the
// directions of the four main compass directions.

		f_model [((X)*127)+(Y-D_xy)] = iter8;
		f_model [((X)*127)+(Y+D_xy)] = iter8;
		f_model [((X-D_xy)*127)+Y] = iter8;
		f_model [((X+D_xy)*127)+Y] = iter8;

// These lines assign terrain[] array elevation values to the points down from and right of the current point.

		terrain [((X)*127)+(Y+D_xy)] = vari8(iter8,X,Y);
		terrain [((X+D_xy)*127)+Y] = vari8(iter8,X,Y);

// These lines asisgn terrain[] elevation values to the points up from and to the left of the current central position.
// As there may already have been elevation values asssigned to these positions, the algorithm checks first for non-zero
// values in those positions.

		if (terrain[((X)*127)+(Y-D_xy)])
			terrain [((X)*127)+(Y-D_xy)] = (vari8(iter8,X,Y)/2 + (terrain[((X)*127) +(Y-D_xy)])/2);
		else
			terrain [((X)*127) + (Y-D_xy)] = vari8(iter8,X,Y);

		if (terrain[((X-D_xy)*127)+Y])
			terrain [((X-D_xy)*127)+Y] = (vari8(iter8,X,Y)/2 +(terrain[((X-D_xy)*127)+Y])/2);
		else
			terrain [((X-D_xy)*127)+Y] = vari8(iter8,X,Y);
		}
	 }       // end of y for loop
	}       // end of x for loop

// These lines draw the f_model[] array to the screen, showing the network derived above.

	for (X = 0; X < 127; X++)
		{
		for (Y = 0; Y < 127; Y++)
			{
			if (f_model[(X*127)+Y] != 15)
				draw(X,Y,13 - ((f_model[(X*127)+Y] - 1)*2));
			}
		}
	}    // end of for iter8 loop.

// These lines draw the legend of the f_model[] array to the screen beside the array.

setcolor(14);
draw (-10, 6, 15);  outtextxy(50,70,"Iteration 1");
draw (-10, 11, 13); outtextxy(50,85,"Iteration 2");
draw (-10, 16, 11); outtextxy(50,100,"Iteration 3");
draw (-10, 21, 9);  outtextxy(50,115,"Iteration 4");
draw (-10, 26, 7);  outtextxy(50,130,"Iteration 5");
draw (-10, 31, 5);  outtextxy(50,145,"Iteration 6");

outtextxy(55, 55, "LEGEND");
setcolor(0);
	outtextxy(getmaxx()/2, getmaxy()-15, "Generating fractal modelling framework");
setcolor(13);
	outtextxy (getmaxx()/2, getmaxy()-15, "Pseudo-fractal modelling framework complete");
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
noise = getche();
setcolor(0);
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");

draw (-10, 6, 0);   outtextxy(50,70,"Iteration 1");
draw (-10, 11, 0);  outtextxy(50,85,"Iteration 2");
draw (-10, 16, 0);  outtextxy(50,100,"Iteration 3");
draw (-10, 21, 0);  outtextxy(50,115,"Iteration 4");
draw (-10, 26, 0);  outtextxy(50,130,"Iteration 5");
draw (-10, 31, 0);  outtextxy(50,145,"Iteration 6");
outtextxy(55, 55, "LEGEND");
setcolor(13);   outtextxy (getmaxx()/2, getmaxy()-5, "Generating terrain model");

// The following lines draw the terrain[] model to the screen, overwriting the previously drawn f_model[] array.

for (X = 0; X < 127; X++)
	for (Y = 0; Y < 127; Y++)
	  draw (X, Y, (int)(7.4444 + (terrain[((X)*127) + Y]/3600.0)));

// These lines draw the legend for the terrain elevation model.

setcolor(14);
bar(0,47,120,300);
rectangle(0,47,120,300);
settextjustify(2,1);
draw (-8, 13, 0);    draw(-8, 14, 0);         outtextxy(95,91,"0.0 -  3.6");
draw (-7, 13, 0);    draw(-7, 14, 0);
draw (-8, 18, 1);    draw(-8, 19, 1);         outtextxy(95,106,"3.6 -  7.1");
draw (-7, 18, 1);    draw(-7, 19, 1);
draw (-8, 23, 2);    draw(-8, 24, 2);         outtextxy(95,121,"7.1 - 10.7");
draw (-7, 23, 2);    draw(-7, 24, 2);
draw (-8, 28, 3);    draw(-7, 28, 3);         outtextxy(95,136,"10.7 - 14.3");
draw (-8, 29, 3);  draw(-7, 29, 3);
draw (-8, 33, 4);  draw(-7, 33, 4);         outtextxy(95,151,"14.3 - 17.9");
draw (-8, 34, 4);  draw(-7, 34, 4);
draw (-8, 38, 5);  draw(-7, 38, 5);         outtextxy(95,166,"17.9 - 21.4");
draw (-8, 39, 5);  draw(-7, 39, 5);
draw (-8, 43, 6);  draw(-7, 43, 6);         outtextxy(95,181,"21.4 - 25.0");
draw (-8, 44, 6);  draw(-7, 44, 6);
draw (-8, 48, 7);  draw(-7, 48, 7);         outtextxy(95,196,"25.0 - 28.6");
draw (-8, 49, 7);  draw(-7, 49, 7);
draw (-8, 53, 8);  draw(-7, 53, 8);         outtextxy(95,211,"28.6 - 32.1");
draw (-8, 54, 8);  draw(-7, 54, 8);
draw (-8, 58, 9);  draw(-7, 58, 9);         outtextxy(95,226,"32.1 - 35.7");
draw (-8, 59, 9);  draw(-7, 59, 9);
draw (-8, 63, 10); draw(-7, 63, 10);        outtextxy(95,241,"35.7 - 39.3");
draw (-8, 64, 10); draw(-7, 64, 10);
draw (-8, 68, 11); draw(-7, 68, 11);        outtextxy(95,256,"39.3 - 42.9");
draw (-8, 69, 11); draw(-7, 69, 11);
draw (-8, 73, 12); draw(-7, 73, 12);        outtextxy(95,271,"42.9 - 46.4");
draw (-8, 74, 12); draw(-7, 74, 12);
draw (-8, 78, 13); draw(-8, 79, 13);        outtextxy(95,286,"46.4 - 50.0");
draw (-7, 78, 13); draw(-7, 79, 13);
settextjustify(1,1);
outtextxy(61, 59, "LEGEND");
outtextxy(61, 69, "elevation (m)");

setcolor(0); outtextxy (getmaxx()/2, getmaxy()-15, "Pseudo-fractal modelling framework complete");
		 outtextxy (getmaxx()/2, getmaxy()-5, "Generating terrain model");
setcolor(13);  outtextxy (getmaxx()/2, getmaxy()-15, "Terrain model generated");
		 outtextxy (getmaxx()/2, getmaxy()-5, "Press any key to continue");
noise = getche();
setcolor(0); outtextxy (getmaxx()/2, getmaxy()-5, "Press any key to continue");
setcolor(13);  outtextxy (getmaxx()/2, getmaxy()-5, "Smoothening terrain model");
}

/////////////////////////////////////DRAW()//FUNCTION/////////////////////////////////////////////////////////////////////
/*      This simple function draws a three pixel by three pixel block to the screen centred at the point determined by the
arguments X_pos, Y_pos.  It was made a function because it is used so often. */

void draw(int X_pos, int Y_pos, int col)
{
putpixel (129 + X_pos*3, 49 + Y_pos*3, col);    putpixel (129 + X_pos*3, 51 + Y_pos*3, col);
putpixel (129 + X_pos*3, 50 + Y_pos*3, col);    putpixel (130 + X_pos*3, 50 + Y_pos*3, col);
putpixel (130 + X_pos*3, 49 + Y_pos*3, col);    putpixel (130 + X_pos*3, 51 + Y_pos*3, col);
putpixel (131 + X_pos*3, 49 + Y_pos*3, col);    putpixel (131 + X_pos*3, 51 + Y_pos*3, col);
putpixel (131 + X_pos*3, 50 + Y_pos*3, col);
}

///////////////////////////////////VARI8()//FUNCTION///////////////////////////////////////////////////////////////////////////
/*      This is the function which, in all of the positions which it is called in the terrain_gen() function above, generates a
new elevation value, which it then returns to the calling function.  It takes as arguments the current scale factor (denoted in
the parent function terrain_gen() as iter8), as well as the array position from which the currently active array position is
derived; that is, (countX, countY) in terrain_gen().  The function begins by assigning the elevation value of the parent array
position (midX, midY) to old_value.  It then creates a new value randomly, defining the range through the "scale" variable, which
is passed to the function as iter8() by terrain_gen().  If the random number generated was greater than half of the range, it
(rnd_value) is added to old_value.  If not, it is subtracted.  The resulting value is then assigned to new_value, which is then
returned to the calling function. */

int vari8(scale, midX, midY)
unsigned char scale, midX, midY;
{
int new_value, old_value, var_factor;
unsigned int rnd_value;

if (scale == 1)      var_factor = 44800;  // These lines assign the possible range of vertical values, a number which is
else if (scale == 2) var_factor = 22400;  // halved with every iteration.
else if (scale == 3) var_factor = 11200;
else if (scale == 4) var_factor = 5600;
else if (scale == 5) var_factor = 2800;
else if (scale == 6) var_factor = 1400;

old_value = terrain[(midX*127) +midY];  // the elevation of the central calling position is copied to "old_value".
rnd_value = random(var_factor);      // the random number (between zero and the value "var_factor") is assigned to rnd_value
new_value = old_value + ((var_factor/2) - rnd_value); // The new elevation value is assigned by adding a modified rnd_value to
									// old_value.  Since the modified rnd_value may be below zero, the new value
									// may be below old_value.
return(new_value);            // This line returns the new elevation value to the calling function.
}

///////////////////////////////////TERRAIN_REC()//FUNCTION////////////////////////////////////////////////////////////////////////
/* This function records the terrain model in use to disk, for use with teh Idrisi GIS as a digital elevation model.  The function
works through opening a file in either text (ASCII) or binary format, as specified by the user.  This file is then written-to for
the 16129 positions in the terrain model.  The numbers written are the Terrain Evolution Simulator vertical units, which are scaled
so that each is equal to 1mm in elevation.  The DEM created may be reimported to the TES with no change, through the use of a flag
hidden in the .doc file which accompanies the DEM.  The flag used is the insertion of the "ù" bullet, which is character number
249 in the ASCII set, and which looks like
a raised period -> ù <-.  This character is written to document file in place of the colon which should proceed the data format in
the third line of the file.  When a DEM is read into the TES, each string read before either "ascii" or "binary" is found is
searched for the ù character
*/

void terrain_rec()
{
FILE *ofp;
char f_outstring[9],
	D_type_string[6],
		  imgname[13],
		  docname[13];
int output;
int huge *terr_out;

lowcount = 32000;
highcount = -32000;
gotoxy(1,1);

do {
	setcolor(15);
	outtextxy(getmaxx()/2,15,"Please enter the output file name with no extension.:");
	scanf("%s%*c", &f_outstring);
	strcpy (imgname, f_outstring);
	strcat (imgname, ".img");
	strcpy (docname, f_outstring);
	strcat (docname, ".doc");
	setcolor(0);
	outtextxy(getmaxx()/2,15,"Please enter the output file name with no extension.:");
	}    while (strchr(f_outstring, '.') != NULL);

gotoxy(1,1);							// These two lines clear the user-entered filenames
printf("                \r");		// once the files have been saved.

do {
	setcolor(15);
	outtextxy(getmaxx()/2,15,"Do you wish to record to ASCII or binary format?[A/B]:");
	D_type = getch();
	setcolor(0);
	outtextxy(getmaxx()/2,15,"Do you wish to record to ASCII or binary format?[A/B]:");
	D_type = toupper(D_type);

	if (!((D_type == 'A') || (D_type == 'B')))
		{
		sound(1000);
		delay(250);
		nosound();
		setcolor(13);
		outtextxy(getmaxx()/2, 25, "ONLY ENTER AN 'A' OR 'B'!");
		}
	}    while (!((D_type == 'A') || (D_type == 'B')));

if (D_type == 'A')
	{
	strcpy (D_type_string, "ascii");
	ofp = fopen (imgname, "w");   // open file named tempname in ASCII mode...

	for (X = 0 ; X < 127 ; X++)
		{
		for(Y = 0 ; Y < 127 ; Y++)
			{
//			output = 12500 + (terrain[(Y*127)+X]/2);   // terrain[] elevation values scaled.
			output = terrain[(Y*127)+X];
			fprintf (ofp, "%d\n", output);          // values written to disk.
			if (output < lowcount)
				lowcount = output;
			if (output > highcount)
				highcount = output;
			}
		}
	fclose(ofp);  // .img file closed.
	}
else
	{
	strcpy (D_type_string, "binary");

	ofp = fopen (imgname, "wb");   // open file named tempname in ASCII mode

	terr_out = (int huge*) farcalloc(16129, 2);
	if (terr_out == NULL)
		{
		closegraph();
		farfree(f_model);
		farfree(terrain);
		farfree(delta_z);
		farfree(entrain);
		farfree(river_a);
		printf("error creating terr_out array - insufficient memory!\n");
		getch();
		abort();
		}

	for (X = 0 ; X < 127 ; X++)
		{
		for(Y = 0 ; Y < 127 ; Y++)
			{
//			terr_out[(Y*127)+X] = 12500 +(terrain[(X*127)+Y]/2);   // terrain[] elevation values scaled, flipped in order...
			terr_out[(Y*127)+X] = terrain[(X*127)+Y];
			if (terr_out[(Y*127)+X] < lowcount)
				lowcount  = terr_out[(Y*127)+X];
			if (terr_out[(Y*127)+X] > highcount)
				highcount = terr_out[(Y*127)+X];
			}
		}
	for (output = 0; output < 16129; output++)
		fwrite (&terr_out[output], 2, 1, ofp);

	farfree(terr_out);
	fclose(ofp);  // .img file closed.
	}

setcolor(0);
outtextxy(getmaxx()/2, 25, "ONLY ENTER AN 'A' OR 'B'!");

ofp = fopen(docname, "w");    // .doc file (<filename.doc>) opened for the writing to disk of the following lines.
fprintf(ofp, "file title  : Terrain generated by the Evolution Simulator\n");
fprintf(ofp, "data type   : integer\n");
fprintf(ofp, "file type   ù %s\n", D_type_string);
fprintf(ofp, "columns     : 127\n");
fprintf(ofp, "rows        : 127\n");
fprintf(ofp, "ref. system : plane\n");
fprintf(ofp, "ref. units  : m\n");
fprintf(ofp, "unit dist.  : 10.0000000\n");
fprintf(ofp, "min. X      : 0.0000000\n");
fprintf(ofp, "max. X      : 1270.0000000\n");
fprintf(ofp, "min. Y      : 0.0000000\n");
fprintf(ofp, "max. Y      : 1270.0000000\n");
fprintf(ofp, "pos'n error : unknown\n");
fprintf(ofp, "resolution  : 10.0\n");
fprintf(ofp, "min. value  : %d\n", lowcount);  // the lowest value recorded is inserted to the .doc file here
fprintf(ofp, "max. value  : %d\n", highcount); // the highest value recorded is inserted to the .doc file here
fprintf(ofp, "value units : unspecified\n");
fprintf(ofp, "value error : unknown\n");
fprintf(ofp, "flag value  : none\n");
fprintf(ofp, "flag def'n  : none\n");
fclose(ofp);
lowcount = 32000;
highcount = -32000;
gotoxy(1,1);
printf("                \r");
}

//////////////////////////////////SMOOTH_4STATS()//FUNCTION////////////////////////////////////////////////////////////////////
/* The following code is designed to smoothen the terrain, to make its slopes more continuous, without jeopardizing the overall
shape of the surface.  This is accomplished through the use of a travelling window as outlined in the blurb above the values_gen()
code.  The window is used such that the current active position is set to the average of the four, six, or nine positions in the
active window.  This smoothing removes the unrealistic sharpness and obviously artificial terrain shapes which are a result of the
terrain model generation process.
*/

int smooth_4stats()
{
long      sum;    // the sum of all terrain elevation values for positions in the window.
unsigned int divisor;   // used to derive an average of all window elevation values as a divisor of "sum".  This is assigned a
				 // value by determining the position of the active window in the river_a array.
char      across,  // the horizontal count across the active window.
			 along,   // the vertical count across the active window.
			 pass;    // number of passes the smoothing algorithm makes

int huge    *tsmooth; // memory block used to hold terrain values during smoothening

tsmooth = (int huge*) farcalloc(16129, 2);
if (terrain == NULL)
 {
 printf("error creating tsmooth array - insufficient memory!\n");
 return(0);
 }

setfillstyle(1,0);

/* This code determines the position of the active window within the river_a array by finding the position of the active central
point.  In this manner, a window in the corner is assigned a 2 x 2 dimension for the calucation of sum and divisor values, an edge
windor is assigned a shape of 3 x 2 positions, and all other windows 3 x 3. */

for (pass = 0; pass < 2; pass++)
	{
	for (X = 0; X < 127; X++)
		{
		for (Y = 0; Y < 127; Y++)
		{
		sum = 0;

		if (X == 0)                     {  A = 0;  B = 2;  divisor = 2;    }
		else if (X == 126)              {  A = -1; B = 1;  divisor = 2;    }
		else if ((X > 0) && (X < 126))  {  A = -1; B = 2;  divisor = 3;    }

		if (Y == 0)                     {  C = 0;  D = 2;  divisor *= 2;   }
		else if (Y == 126)              {  C = -1; D = 1;  divisor *= 2;   }
		else if ((Y > 0) && (Y < 126))  {  C = -1; D = 2;  divisor *= 3;   }

/* Using the parameters determined above, the sum of all elevation values within the active window is found, and then divided by
the appropriate value to come up with a sum.  This is then assigned to the entrain model, and added to the running total avecount
for later division by the size of the array (16129 positions).*/

		for (across = A; across < B; across++)
		for (along = C; along < D; along ++)
			sum += terrain[((X+across)*127) + (Y+along)];
		tsmooth[(X*127) + Y] = (sum / divisor);
		}
	}

// These lines draw the smoothed terrain model[] to the screen, and record the lowest and highest elevation values in the array.

	for (X = 0; X < 127; X++)
		{
		for (Y = 0; Y < 127; Y++)
			{
			terrain[(X*127) + Y] = tsmooth[(X*127) + Y];
			if (pass == 1)
				{
				draw (X, Y, (int)(7.4444 + (terrain[(X*127) + Y]/3600.0)));
				if (tsmooth[(X*127) + Y] < lowcount)
					lowcount = tsmooth[(X*127) + Y];
				else if (tsmooth[(X*127) + Y] > highcount)
					highcount = tsmooth[(X*127) + Y];
				avecount += tsmooth[(X*127) + Y];
				}
			}
		}
	}    // end of pass loop

farfree(tsmooth);

setcolor(0);
	outtextxy (getmaxx()/2, getmaxy()-15, "Terrain model generated");
	outtextxy (getmaxx()/2, getmaxy()-5, "Smoothening terrain model");
setcolor(13);
	outtextxy (getmaxx()/2, getmaxy()-15, "Terrain model smoothened");
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");

// These lines display the highest, lowest, and average elevation values in the model.

hold_v = ((highcount/1000.0) + 25.0);
sprintf (output_h, "Highest elevation %.1f m", hold_v);
outtextxy (getmaxx()/2, 15, output_h);

hold_v = (avecount / (16129000.0)) + 25.0;
sprintf (output_a, "Average elevation %.1f m", hold_v);
outtextxy (getmaxx()/2, 25, output_a);

hold_v = ((lowcount/1000.0) + 25.0);
sprintf (output_l, "Lowest elevation %.1f m", hold_v);
outtextxy (getmaxx()/2, 35, output_l);

noise = getch();
setcolor(0);
outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
setcolor(0);
bar (200, 0, 450, 45);

// These lines offer the choice to record the DEM as it currently is to a DEM.

if (!(ask))
	{
	setcolor(13);   outtextxy (getmaxx()/2, getmaxy()-5, "Do you wish to save this model to an Idrisi DEM? [y/n]");
	noise = getch();
	setcolor(0);    outtextxy (getmaxx()/2, getmaxy()-5, "Do you wish to save this model to an Idrisi DEM? [y/n]");
	if ((noise == 'y') || (noise == 'Y'))   terrain_rec();
	}
setcolor(13);
	outtextxy (getmaxx()/2, getmaxy()-5, "Now generating aspect and slope values");
return(1);
}

/////////////////////////////////VALUES_GEN()//FUNCTION///////////////////////////////////////////////////////////////////////////
/* This function assigns slope and aspect values to each position in the terrain[] array.  These are held in the delta_z[] and
f_model[] arrays, respectively.  These values are then used to determine the watershed which empties into each point in the array,
which is equated linearly to the flow of water through that 10m x 10m position.  At the same time, the amount of material which
would be transported from each position - a function of the already derived slope and watershed values for that position.  Note
that f_model[] is reused here out of an unwillingness to pile up the variables.
*/
int values_gen(unsigned char isit_first)
{
int      new_value;     // variable used to identify locally lowest elevation & highest local slope.
char				X1,      // temporary X position as watersheds are calculated
					Y1,      // temporary Y position as watersheds are calculated
					DX,      // horizontal distance across window
					DY;      // vertical distance across window
double		 base,      // holder of slope value for power function "pow()"
		 exponent = 1.4;  // holder of exponent of slope for erosional equation
int     min_dz = 1000,
			  max_dz = 0;  // minimum and maximum slope value holders.

// During the first pass of this function only, these lines initiate the river_a[], delta_z[], and entrain[] arrays.

if (isit_first)
	{
	river_a = (unsigned char huge*) farcalloc(16129, 2);
	if (river_a == NULL)
		{
		printf("error creating river_a array - insufficient memory!\n");
		noise = getch();
		return(0);
		}

	delta_z = (int huge*) farcalloc(16129, 2);
	if (delta_z == NULL)
		{
		printf("error creating delta_z array - insufficient memory!\n");
		noise = getch();
		return(0);
		}

	entrain = (int huge*) farcalloc(16129, 2);
	if (entrain == NULL)
		{
		printf("error creating entrain array - insufficient memory!\n");
		noise = getch();
		return(0);
		}
	}

for (X = 0; X < 127; X++)
 {
 for (Y = 0; Y < 127; Y++)
	{
	river_a[(X*127)+Y] = 1;    // initializes the points in river_a[] to one.
	delta_z[(X*127)+Y] = 0;       // initializes the points in delta_z[] to zero.
	entrain[(X*127)+Y] = 0;       // initializes the points in entrain[] to zero.

/* The following lines determine the slope at each point in the array toward the aspect of greatest down-hill direction.  These
are assigned to the delta_z[] array for all points.  The aspect of these recorded slopes are kept in the array f_model[]*/

	if (X == 0)       {  A = 0; B = 2;  }
	else if (X == 126)      {  A = -1;  B = 1; }
	else                    {  A = -1;  B = 2; }

	if (Y == 0)             {  C = 0; D = 2;  }
	else if (Y == 126)      {  C = -1;  D = 1; }
	else                    {  C = -1;  D = 2; }

	for (DX = A; DX < B; DX++)
	 {
	 for (DY = C; DY < D; DY++)
		{
		switch (DX*DY)
		 {
		 case (-1):     case (1):
			new_value = (int)(((terrain[(X*127)+Y] - terrain[((X+DX)*127)+Y+DY])/1.414213562) + 0.5);
			break;
		 case (0):
			new_value = (terrain[(X*127)+Y] - terrain[((X+DX)*127)+Y+DY]);
			break;
		 }
		if (new_value > delta_z[(X*127)+Y])
		 {
		 delta_z[(X*127)+Y] = new_value;
		 if ((DX == -1) && (DY == -1)) f_model[(X*127)+Y] = 1;  // the aspect value for each position is
		 if ((DX ==  0) && (DY == -1)) f_model[(X*127)+Y] = 2;  // found with these lines, which determine
		 if ((DX ==  1) && (DY == -1)) f_model[(X*127)+Y] = 3;  // the direction based on the X and Y offset,
		 if ((DX ==  1) && (DY ==  0)) f_model[(X*127)+Y] = 4;  // which may range from -1 to 1 each.  The
		 if ((DX ==  1) && (DY ==  1)) f_model[(X*127)+Y] = 5;  // directions assigned range from 1 through 8
		 if ((DX ==  0) && (DY ==  1)) f_model[(X*127)+Y] = 6;  // starting in the upper left.
		 if ((DX == -1) && (DY ==  1)) f_model[(X*127)+Y] = 7;
		 if ((DX == -1) && (DY ==  0)) f_model[(X*127)+Y] = 8;
		 }
		}
	 }             // end of for DY
	if (delta_z[(X*127)+Y] == 0)    f_model[(X*127)+Y] = 0;

// The following lines record the minimum and maximum slopes found, a process which is only enacted in the first call of the
// function, since doing so each time would slow the evolution process.

	if (isit_first)
	 {
	 hold_v += delta_z[(X*127)+Y];
	 if (delta_z[(X*127)+Y] > max_dz) max_dz = delta_z[(X*127)+Y];
	 else if (delta_z[(X*127)+Y] < min_dz) min_dz = delta_z[(X*127)+Y];
	 }
	}
 }

// These lines write the minimum, maximum, and mean slope values in the delta_z[] array to the screen.

if (isit_first)
 {
 setcolor(14);
 base = tan((double)(max_dz/10000.0)) * 57.29577952;
 sprintf(output_h, "Highest slope %.1fø", (float)base);
 outtextxy(getmaxx()/2, 15, output_h);

 hold_v /= 16129;
 base = tan((double)(hold_v/10000.0)) * 57.29577952;
 sprintf(output_a, "Average slope %.1fø", (float)base);
 outtextxy(getmaxx()/2, 25, output_a);

 base = tan((double)(min_dz/10000.0)) * 57.29577952;
 sprintf(output_l, "Lowest slope  %.1fø", (float)base);
 outtextxy(getmaxx()/2, 35, output_l);

 setcolor(0);
	outtextxy (getmaxx()/2, getmaxy()-15, "Terrain model smoothened");
	outtextxy (getmaxx()/2, getmaxy()-5, "Now generating aspect and slope values");
 setcolor(13);
	outtextxy (getmaxx()/2, getmaxy()-15, "Slope and aspect model generated");
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
 noise = getch();
 setcolor(0);
	outtextxy (getmaxx()/2, getmaxy()-15, "Slope and aspect model generated");
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
 setcolor(13);
	outtextxy (getmaxx()/2, getmaxy()-15, "Now generating watersheds & sediment values");
	outtextxy (getmaxx()/2, getmaxy()-5, "This takes time - the dot traces progress");
 }

/* This code determines the watershed values at each point by searching through the entire array for non-zero slopes.  For each
such value found, a subroutine follows the path downhill until a zero slope value is found.  With every position found, the
watershed value is incremented by one, to indicate that the first non-zero slope value position (at which the subroutine began) is
contained within that position's watershed.  This is accomplished through the determination of DX and DY from the aspect direction
given in f_model[] for each position.  These values, in turn, are added to the active X and Y coordinates so that the new,
downhill (X,Y) are found, and then checked for slope value.  In the case of non-zero slope, the value in f_model[] for that
position is incremented by one, and the next downslope position is sought.  For zero slope positions (local lows), no downslope
position is sought.*/

for (X = 0; X < 127; X++)
 {
 for (Y = 0; Y < 127; Y++)
	{
	Y1 = Y;
	X1 = X;
	do {
	 switch ((f_model[(X1*127) + Y1] % 10))
		{
		case 1:  DX = -1;    DY = -1;    break; // These lines recreate the X and Y offset values used in the
		case 2:  DX = 0;     DY = -1;    break; // previous function for use below.
		case 3:  DX = 1;     DY = -1;    break;
		case 4:  DX = 1;     DY = 0;     break;
		case 5:  DX = 1;     DY = 1;     break;
		case 6:  DX = 0;     DY = 1;     break;
		case 7:  DX = -1;    DY = 1;     break;
		case 8:  DX = -1;    DY = 0;     break;
		case 0:  DX = 0;     DY = 0;     break;
		}

// The following line adds one to the watershed value stored in river_a[] to the position downhill of the active position.

	 river_a[((X1+DX)*127)+(Y1+DY)]++;

// The following lines calculate the erosion due to wash and rilling which take place at each position.  If several positions
// drain to the same position, that position is passed through by the algorithm several times, and the wash/rilling effect
// would be calculated each time, if the position were not flagged somehow after the first calculation.  The flag used is the
// addition of ten to the f_model[] array for that position.  While this has no effect on the aspect values held in that array,
// it allows for the determination of a previous calculation of that position's wash/rill erosion effects.  The equation used is
// ë = (tan1.4à * L0.6)/10, where à is slope angle, and L is ground length of slope.

	 if (f_model[(X1*127)+Y1] < 10)
		{
		base = (double) (delta_z[(X1*127)+Y1]/10000.0);
		new_value = (int)(0.5 + (25.11886431 * pow(base, exponent)));
		entrain[(X1*127)+Y1] += new_value;
		entrain[((X1+DX)*127)+Y1+DY] -= new_value;
		f_model[(X1*127)+Y1] += 10;
		}
	 if (isit_first)
		{
		draw(X1,Y1,14);
		draw(X1,Y1,(int)(7.4444 + (terrain[(X1*127)+Y1]/3600.0)));
		}

	 X1 += DX;
	 Y1 += DY;
	 } while ((f_model[(X1*127)+Y1]) && (X1>=0) && (Y1>=0) && (X1<=126) && (Y1<=126) && (delta_z[(X1*127)+Y1]));
	}
 if (!isit_first)
	printf ("\r%.1f", ((X*Y)/160.02));  // This line tracks percentage progress for the all iterations above the first.
 }

/* At the end of every running of the values_gen() function, the following code draws the new terrain[] model to the screen,
including the streams which might form upon the surface.  No streams are assumed to form below a watershed area of 1000mý, which
yields a flow of 400 cubic metres per year if annual rainfall is assumed to approximate that of southern Ontario (800mm/yr), and
that half of all precipitation is lost to evaporation and absorption by plants and soil.  Assuming the annual precipitation value
of 800 mm allows us to exclude rainsplash effects from the calculation as vegetation cover would be dense enough to fully shield
any loose soil (see paper). */

 for (X = 0; X < 129; X++)
	{
	for (Y = 0; Y < 127; Y++)
	 {
	 if (!isit_first && X < 127)
		draw(X, Y, (int)(7.444 + (terrain[(X*127)+Y]/3600.0)));
	 if (river_a[((X-2)*127)+Y] > 10 && (X > 1) && (rivers))
		{
		putpixel(130 + ((X-2)*3), 50 + (Y*3), 14);
		switch ((f_model[((X-2)*127) + Y]%10))
		 {
		 case 1: putpixel(129 + (X-2)*3, 49 + Y*3, 14);
			 putpixel(128 + (X-2)*3, 48 + Y*3, 14);      break;
		 case 2: putpixel(130 + (X-2)*3, 49 + Y*3, 14);
			 putpixel(130 + (X-2)*3, 48 + Y*3, 14);      break;
		 case 3: putpixel(131 + (X-2)*3, 49 + Y*3, 14);
			 putpixel(132 + (X-2)*3, 48 + Y*3, 14);      break;
		 case 4: putpixel(131 + (X-2)*3, 50 + Y*3, 14);
			 putpixel(132 + (X-2)*3, 50 + Y*3, 14);      break;
		 case 5: putpixel(131 + (X-2)*3, 51 + Y*3, 14);
			 putpixel(132 + (X-2)*3, 52 + Y*3, 14);      break;
		 case 6: putpixel(130 + (X-2)*3, 51 + Y*3, 14);
			 putpixel(130 + (X-2)*3, 52 + Y*3, 14);      break;
		 case 7: putpixel(129 + (X-2)*3, 51 + Y*3, 14);
			 putpixel(128 + (X-2)*3, 52 + Y*3, 14);      break;
		 case 8: putpixel(129 + (X-2)*3, 50 + Y*3, 14);
			 putpixel(128 + (X-2)*3, 50 + Y*3, 14);      break;
		 case 0: draw((X-2),Y,14);     break;
		 }       // end of switch
		}
	 }
	}


if (isit_first)
	{
	setcolor(0);
	 outtextxy (getmaxx()/2, getmaxy()-15, "Now generating watersheds & sediment values");
	 outtextxy (getmaxx()/2, getmaxy()-5, "This takes time - the dot traces progress");
	setcolor(13);
	 outtextxy (getmaxx()/2, getmaxy()-15, "Erosion model generated");
	 outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
noise = getch();
	setcolor(0);
	 outtextxy (getmaxx()/2, getmaxy()-15, "Erosion model generated");
	 outtextxy (getmaxx()/2, getmaxy()-5, "press any key to continue");
	setcolor(13);
	 outtextxy (getmaxx()/2, getmaxy()-15, "Terrain evolution in progress");
	 outtextxy (getmaxx()/2, getmaxy()-5, "press any key to halt (then wait)");
	}
bar (200, 0, 450, 45);
return(1);
}

//////////////////////////////////////ERODE()//FUNCTION//////////////////////////////////////////////////////////////////////////
/*  This function is responsible for figuring the effects of erosion - as determined above - upon the model terrain.  It also
calculates the effect of erosion due to the presense of small streams, which form with a least watershed value of 1000mý.  The
function runs until a key is pressed, and calls the values_gen() function with each iteration. */

void erode()    // river_a = drainage area, f_model[] = aspect, delta_z[] = slope
{
char  keep_going = 1,	// allows resuming of interrupted simulation
		DX,   // X offset in array
		DY;   // Y offset in array
int local_lrec;     // record of locally lowest point

unsigned int erosion_count = 1;
gotoxy(1,1);

while (keep_going)
	{
	while (!kbhit())
		{
		printf ("\r\t\t\t\t   Year %u", erosion_count); // This line outputs the current year each iteration.
		lowcount = 31999;
		highcount = 0;

		for (X = 0; X < 127; X++)
			{
			for (Y = 0; Y < 127; Y++)
				{

// These lines calculate the erosion by channel formation, using the equation
// ë = a * W * A * bR * tanà, where ë is denudation rate in mm/y, a is 1/40000mm/(mm*mý), W is watershed size in array units, A
// is size of array unit in mý, b is runoff coefficient (0.5), R is runoff (800mm/yr),
// and à is angle of slope.  This equation boils down to ë = W * tanà, and is encoded as
// ë = river_a[(X*127)+Y] * (delta_z[(X*127)+Y]/10000), where delta_z[xy] is the change in elevation for the position (x,y),
// 10000 is the ground length of slope in mm, and river_a[xy] is the watershed at (x,y).
// Note that the rate of deposition of the material thus flushed out of the watershed is a function of the watershed size and
// the average slope of the watershed, which should, statistically speaking, be equal to the average slope of the entire
// model (and therefore is equal to 4ø; tan(4ø) is 0.069926812).  This erosion takes place in the position within the watershed
// with a zero watershed; that is, the low to which the river feeds.  It is therefore possible that considerably less material
// is being deposited to the mouth of system than is being eroded from the watershed, if the watershed is particularly steep.
// However, this was the only method of deposition based on channel entrainment which could be realistically modelled.

				if ((river_a[(X*127)+Y] >= 10) && (delta_z[(X*127)+Y]))
					entrain[(X*127)+Y] += (int) (0.5 + (river_a[(X*127)+Y] * (delta_z[(X*127)+Y]/10000.0)));
				else if (river_a[(X*127)+Y] >= 10 && (!delta_z[(X*127)+Y]))
					entrain[(X*127)+Y] -= (int) (0.5 + (river_a[(X*127)+Y] * 0.069926812));

// The following lines cause the "erosion" to occur on the terrain model.  This is done by subtracting the amount of entrained
// material (in mm/yr) occuring at each position (and thus being removed) from the current elevation (in mm) for each year.  If
// the amount of entrained material is negative - a feat which occurs due to deposition of material entrained from higher
// positions - the effect is to subtract a negative, thus increasing the elevation.

				terrain[(X*127)+Y] -= entrain[(X*127)+Y];
				}
			}

// The following block calculates the lowest point surrounding each point in the array.  If the local entrainment rate was
// positive at the time of erosion/deposition calculation just previous (meaning erosion occurred), the new elevation is
// checked against that of its neighbours.  If the new elevation is found to be lower than its neighbours, it is corrected
// artificially to equal an elevation of one millimetre above that lowest neighbour.  This ensures that no erosion could
// have taken place when the processes of erosion became to little to result in erosion.  This change from an erosional to
// non-erosional regime would have occurred when erosion removed the sufficient gradient for further erosion.  The corrected
// elevation is set to 1 mm above the lowest neighbour so that the previous drainage regime remains intact.
// The same result occurs if the process of deposition resulted in a new local high being created.  This result is possible in
// the instance where a large amount of sediment is delivered to the array position which is situated at the bottom of a large
// watershed.  The bottom position of a 40 000 mý watershed, for instance, would receive a blanket of 28 mm of sediment over
// the 100mý of the unit.  This could occur even though the position is only a very few millimetres below its neighbours in
// elevation, thus producing an artificial mound, which in reality would have been spread by the water over its neighbours as
// well.  The correction in this case would mean that 2.7m3 goes unaccounted for, but is, in my opinion, more realistic than
// the creation of a false local high, while it allows for the filling of depressions.


		for (X = 0; X < 127; X++)
			{
			for (Y = 0; Y < 127; Y++)
				{
				local_lrec = 31999;
				if (X == 0)             {   A = 0;  B = 2;  }
				else if (X == 126)      {   A = -1; B = 1;  }
				else                    {   A = -1; B = 2;  }

				if (Y == 0)             {   C = 0;  D = 2;  }
				else if (Y == 126)      {   C = -1; D = 1;  }
				else                    {   C = -1; D = 2;  }

				for (DX = A; DX < B; DX++)
					{
					for (DY = C; DY < D; DY++)
						{
						if ((terrain[((X+DX)*127)+Y+DY] < local_lrec) && (((DX*2)+DY) != 0))
							local_lrec = terrain[((X+DX)*127)+Y+DY];
						}
					}

				if ((entrain[(X*127)+Y] < 0) && (terrain[(X*127)+Y] > local_lrec))    // entrained is negative - deposition
					terrain[(X*127)+Y] = local_lrec +1;
				else if ((entrain[(X*127)+Y] > 0) && (terrain[(X*127)+Y] < local_lrec))    // entrained is positive - erosion
					terrain[(X*127)+Y] = local_lrec + 1;

// These lines record the highest and lowest new terrain values thus resulting.

				if (terrain[(X*127)+Y] < lowcount)
					lowcount = terrain[(X*127)+Y];
				else if (terrain[(X*127)+Y] > highcount)
					highcount = terrain[(X*127)+Y];
				}
			}
		setcolor(13);
		values_gen(0);
		erosion_count++;
		}
	noise = getch();	// This line reads in the key-press used to interrupt the program
	setcolor(13);
	outtextxy(getmaxx()/2, 15, "Do you wish to continue? [y/n]");
	noise = getch();
	setcolor(0);
	outtextxy(getmaxx()/2, 15, "Do you wish to continue? [y/n]");
	if ((noise == 'y') || (noise == 'Y')) keep_going = 1;
	else keep_going = 0;
	}

	printf ("\r");
	setcolor(0);
	outtextxy (getmaxx()/2, getmaxy()-15, "Terrain evolution in progress");
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to halt (then wait)");
	setcolor(13);
	outtextxy (getmaxx()/2, getmaxy()-15, "Halted by user - this is the final terrain");
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to exit");
	noise = getch();
	setcolor(0);
	outtextxy (getmaxx()/2, getmaxy()-5, "press any key to exit");
if (!(ask))
	{
	setcolor(13);   outtextxy (getmaxx()/2, getmaxy()-5, "Do you wish to save this model to an Idrisi DEM? [y/n]");
	noise = getche();
   setcolor(0);    outtextxy (getmaxx()/2, getmaxy()-5, "Do you wish to save this model to an Idrisi DEM? [y/n]");
   if ((noise == 'y') || (noise == 'Y'))   terrain_rec();
   }
}

/* 4p27
   4p27_dma
   tmodel
   qmodel
	kmodel
	teevsim             Terrain Evolution Simulator t_ev_sim.exe v 1.06
	t_ev_sim            Terrain Evolution Simulator t_ev_sim.exe v 1.07
	tes1_08             Terrain Evolution Simulator t_ev_sim.exe v 1.08
	tes1_09             " v 1.09 (larger z range, attempt at IBM1851 colour)
	tes1_10             " v 1.10 (again, larger z range)
	tes1_11             " v 1.11 (no reclassed DEMs - plateau effect,
							 fixed colours,
							 elev output in m,
							 fixed flipping of DEMs,
							 added legend for import
							 added stream erosion)
	tes1_12             " v 1.12 (fixed vertical scale to 1 unit ÷ 1mm,
							 fiddled with read-in output, etc.,
							 stream drawing,
							 documentation)
	t_ev_sim				 <-- end of 4p27...
	tes1_14				  TES v 1.13 (interruptable erosion simulation,
								removal of multiple variable,
								reads from binary)
*/
