#********************************************************
# MAKEFILE for BUILDING EXAMPLES FOR HIPO4 LIBRARY
# AUTHOR: GAVALIAN DATE: 10/24/2018
#
# Version modifiée par Felix Touchte Codjo pour son 
# usage personnel. Merci GAVALIAN ! 
# Date : 12 avril 2024
#********************************************************

#PATH2HIPO := /home/touchte-codjo/framework/hipo
PATH2HIPO := /u/scigroup/cvmfs/geant4/almalinux9-gcc11/hipo/4.1.0/

HIPOCFLAGS  := -I$(PATH2HIPO)/hipo4 -I$(PATH2HIPO)/hipo4/chart   
HIPOLIBS    := -L$(PATH2HIPO)/lib -lhipo4 
									
LZ4LIBS     := -L$(PATH2HIPO)/lz4/lib -llz4
LZ4INCLUDES := -I$(PATH2HIPO)/lz4/lib


# ROOT libraries 
ROOTLIBS = $(shell root-config --libs)
# ROOT include flags
ROOTCFLAGS = $(shell root-config --cflags)

CLHEPLIBS = $(shell pkg-config --libs clhep)
CLHEPFLAGS = $(shell pkg-config --cflags clhep)

CCDBLIBS = -L$(CCDB_HOME)/lib -lccdb
CCDBFLAGS = -I$(CCDB_HOME)/include

CXX       := g++
CXXFLAGS  += -Wall -fPIC -std=c++17
LD        := g++
LDFLAGS   :=


#all:  showFile histo plot benchmark kfilter
all: kfilter distance time2distance fitter kfmon lund-file clasrecon kfmon_data fOptions_test alignment lookat10gev lookat10gev_all_hits track_selection wire_disposition_dict wire_disposition occupancy debugHitSelection helium baseline

baseline: baseline.o fOptions.o AhdcCCDB.o
	$(CXX) -o baseline.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

helium: helium.o fOptions.o
	$(CXX) -o helium.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

debugHitSelection: debugHitSelection.o fOptions.o AhdcCCDB.o
	$(CXX) -o debugHitSelection.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

occupancy: occupancy.o fOptions.o
	$(CXX) -o occupancy.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS)

wire_disposition: wire_disposition.o wire_disposition_Dict.o fOptions.o AhdcUtils.o AhdcDetector.o AhdcPulse.o Point3D.o AhdcCCDB.o
	$(CXX) -o wire_disposition.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

wire_disposition_dict.cxx: wire_disposition.h wire_disposition_LinkDef.h # génération du dictionnaire
	rootcling -f $@ -c $^ $(ROOTCFLAGS)

wire_disposition_Dict.o: wire_disposition_Dict.cxx # compilation du dictionnaire
	$(CXX) -c $< -o $@ $(shell root-config --cflags)

track_selection: track_selection.o fOptions.o AhdcUtils.o
	$(CXX) -o track_selection.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS)

lookat10gev: lookat10gev.o fOptions.o
	$(CXX) -o lookat10gev.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS) 

lookat10gev_all_hits: lookat10gev_all_hits.o fOptions.o
	$(CXX) -o lookat10gev_all_hits.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS) 

alignment: alignment.o
	$(CXX) -o alignment.exe $^ $(ROOTLIBS)

fOptions_test: fOptions_test.o fOptions.o
	$(CXX) -o fOptions_test.exe $^

clasrecon: clasrecon.o AhdcDetector.o AhdcPulse.o Point3D.o futils.o 
	$(CXX) -o clasrecon.exe $^ $(HIPOLIBS) $(ROOTLIBS) $(CCDBLIBS) 

kfmon_data: kfmon_data.o AhdcDetector.o AhdcPulse.o Point3D.o futils.o fOptions.o AhdcCCDB.o
	$(CXX) -o kfmon_data.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS) 

kfmon: kfmon.o AhdcDetector.o AhdcPulse.o Point3D.o futils.o 
	$(CXX) -o kfmon.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS) 

lund-file: lund-file.o 
	$(CXX) -o lund-file.exe $^ $(ROOTLIBS) 

fitter: fitter.o 
	$(CXX) -o fitter.exe $^ $(ROOTLIBS) 

time2distance: time2distance.o AhdcCCDB.o futils.o
	$(CXX) -o time2distance.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

distance: distance.o AhdcCCDB.o futils.o
	$(CXX) -o distance.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

kfilter: kfilter.o AhdcCCDB.o futils.o
	$(CXX) -o kfilter.exe $^ $(HIPOLIBS) $(LZ4LIBS) $(ROOTLIBS) $(CCDBLIBS)

# $< représente la première de la cible, i.e histo.o
# $^ représente la liste complète des dépendances

clean:
	@echo 'Removing all build files'
	@rm -rf *.o *~ *.exe example*hipo ./output/*.pdf

%.o: %.cpp
	$(CXX) -c $< -O2 $(CXXFLAGS) $(HIPOCFLAGS) $(LZ4INCLUDES) $(ROOTCFLAGS) $(CLHEPFLAGS) $(CCDBFLAGS) 
	

