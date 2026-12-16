/***********************************************
 * Study the baseline of the waveforms
 *
 * @author Felix Touchte Codjo
 * @date November 26, 2026
 * 
 * ********************************************/

#include <cstdio>
#include <cmath>
#include <random>

#include <vector>
#include <string>
#include <chrono>
#include <fstream>

#include "fOptions.h"
#include "Units.h"

#include "../hipo4/reader.h"
#include "../hipo4/writer.h"

#include "TH1.h"
#include "TH2.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TDirectory.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TStyle.h"
#include "TString.h"
#include "TLegend.h"
#include "TF1.h"
#include "Math/PdfFuncMathCore.h"
#include "TText.h"
#include "THStack.h"
#include "TTree.h"
#include "TMath.h"
#include "TLine.h"

#include "AhdcCCDB.h"
#include "TPaveStats.h"

int Npts = 4; // nb of points for the baseline


/**
 * @brief Return an angle between 0 and 2*pi
 * 
 * @param x 
 * @return double 
 */
double mod2Pi(double x) {
    double r = atan2(sin(x), cos(x)); // is an angle between -pi and pi
    if (r >= 0) {
        return r;
    } else {
        return r + 2*M_PI;
    }
}

/**
 * @brief Return an angle between -pi and +pi
 * 
 * equals atan2(sin(x), cos(x))
 * 
 * @param x 
 * @return double 
 */
double modPi(double x) {
    return atan2(sin(x), cos(x));
}

/**
 * @brief Progress bar
 * 
 * @param state is a number below bar_length
 * @param bar_length is 100 per default
 */
void progressBar(int state, int bar_length = 100) { // state is a number between 0 and 100
    // for the moment the bar length is not variable
    if (state > bar_length) {return ;}
    printf("\rProgress \033[32m\[");
    for (int i = 0; i <= state; i++) {
        printf("#");
    }
    printf("\033[0m");
    for (int i = state+1; i < bar_length; i++) {
        printf(".");
    }
    if (state == 100) {
        printf("\033[32m] \033[1m %d %%\033[0m\n", state);
    } else {
        printf("] %d %%", state);
    }
    fflush(stdout);
}

std::vector<double> linear_regression(const std::vector<double> & x, const std::vector<double> & y) {
    if (x.size() != y.size()) return {0,0};
    int N = x.size();

    double sum_x = 0;
    double sum_y = 0;
    double sum_x2 = 0;
    double sum_y2 = 0;
    double sum_xy = 0;

    for (int i = 0; i < N; i++) {
        sum_x += x[i];
        sum_y += y[i];
        sum_x2 += x[i]*x[i];
        sum_y2 += y[i]*y[i];
        sum_xy += x[i]*y[i];
    }

    std::vector<double> b(2);
    double denum = N*sum_x2 - sum_x*sum_x;
    b[0] = (sum_y*sum_x2 - sum_x*sum_xy)/denum;
    b[1] = (N*sum_xy - sum_x*sum_y)/denum;

    return b;
}

void test_linear_regression() {
    int N = 100;
    std::random_device rd{};
    std::mt19937 gen{rd()};
    std::normal_distribution d{0.0, 1.0};
    std::vector<double> x(N), y(N);
    for (int i = 0; i < N; i++) {
        x[i] = sin(i);
        y[i] = 5 + d(gen) + 4*x[i];
    }
    std::vector<double> b = linear_regression(x,y);
    printf("b[0] = %lf\n", b[0]);
    printf("b[1] = %lf\n", b[1]);

    TCanvas* c = new TCanvas();
    TGraph* gr = new TGraph();
    for (int i = 0; i < N; i++) {
        gr->AddPoint(x[i], y[i]);
    }
    TF1* f1 = new TF1("fit", "[0] + [1]*x", -1, 1);
    f1->SetParameter(0, b[0]);
    f1->SetParameter(1, b[1]);
    gr->SetMarkerStyle(8);
    gr->Draw("ap");
    f1->Draw("l same");
    c->Print("./output/test_linear_regression.pdf");
}

void process_waveform(const std::vector<double> & s, std::string name, TDirectory* dir) {
    int N = s.size();
    std::vector<double> t(2); // trailing edge
    t[0] = 0;
    t[1] = 0;
    for (int i = 0; i < N-1; i++) {
        double tmp = s[i+1]-s[i];
        if (tmp > t[1]) { // catch the maximum slope
            t[1] = tmp;
            t[0] = s[i]-t[1]*i; // y = a*(x-x0) + y0 ==> y = a*x + y0 - a*x0
        }
    }

    std::vector<double> x(Npts), y(Npts);
    for (int i = 0; i < Npts; i++) {
        x[i] = i;
        y[i] = s[i];
    }
    std::vector<double> b = linear_regression(x,y); // baseline

    // Draw waveform
    dir->cd();
    TCanvas* c = new TCanvas();
    TGraph* gr = new TGraph();
    for (int i = 0; i < N; i++) {
        gr->AddPoint(i, s[i]);
    }
    gr->SetMarkerStyle(8);
    gr->SetLineColor(kBlack);
    gr->Draw("apl");

    // Draw trailing edge
    TF1* f1t = new TF1("fit", "[0] + [1]*x", 0, N);
    f1t->SetParameter(0, t[0]);
    f1t->SetParameter(1, t[1]);
    f1t->Draw("l same");

    // Draw baseline
    TF1* f1b = new TF1("fit", "[0] + [1]*x", 0, N);
    f1b->SetParameter(0, b[0]);
    f1b->SetParameter(1, b[1]);
    f1b->Draw("l same");

    // smooth the signal
    TGraph* gr2 = new TGraph();
    for (int i = 0; i < N; i++) {
        if (i > 0 && i < N-1) {
            double adc = (s[i-1] + s[i] + s[i+1])/3;
            gr2->AddPoint(i, adc);
        }
        if (i == 0) {
            double adc = (s[i] + s[i] + s[i+1])/3;
            gr2->AddPoint(i, adc);
        }
        if (i == N-1) {
            double adc = (s[i-1] + s[i] + s[i])/3;
            gr2->AddPoint(i, adc);
        }
    }
    gr2->SetLineStyle(2);
    gr2->SetLineColor(kBlue);
    gr2->SetMarkerColor(kBlue);
    gr2->SetMarkerStyle(8);
    gr2->Draw("pl");

    c->Write(name.c_str());
}

TGraph* getSlopes(TGraph * gr) {
    int N = gr->GetN();
    TGraph * dgr = new TGraph(N-1);
    for (int i = 0; i < N-1; i++) {
        double x1 = gr->GetPointX(i);
        double y1 = gr->GetPointY(i);
        double x2 = gr->GetPointX(i+1);
        double y2 = gr->GetPointY(i+1);
        double slope = (y2-y1)/(x2-x1);
        dgr->SetPoint(i,x1, slope);
    }
    dgr->SetMarkerColor(kRed);
    dgr->SetMarkerStyle(20);
    dgr->SetTitle("Derivate of the pulse; time (ns); slope (ADC/ns)");
    
    return dgr;
}

bool hasAHitOnAlllayers(int trackid, hipo::bank hitBank) {
    using USet = std::unordered_set<long long>;
    USet listOfLayers;
	//std::cout << "Layer triggered : ";
    for (int i = 0; i < hitBank.getRows(); i ++) {
        if (hitBank.getInt("trackid", i) == trackid) {
            int layer = 10*hitBank.getByte("superlayer", i) + hitBank.getByte("layer", i);
            listOfLayers.insert(layer);
			//std::cout << layer << " ";
        }
    }
	//std::cout << std::endl;
    USet allLayers = {11, 21, 22, 31, 32, 41, 42, 51};
    USet r;
	//std::cout << "r : ";
    for (auto x : allLayers) {
        if (listOfLayers.count(x)) {
            r.insert(x);
			//std::cout << x << " ";
        }
    }
	//std::cout << " (size : "<< r.size() << ")" << std::endl;
    return r.size() == 8;
}

bool hasAHitOnAllSuperlayers(int trackid, hipo::bank hitBank) {
    using USet = std::unordered_set<long long>;
    USet listOfSLayers;
	//std::cout << "Super Layer triggered : ";
    for (int i = 0; i < hitBank.getRows(); i ++) {
        if (hitBank.getInt("trackid", i) == trackid) {
            int slayer = hitBank.getByte("superlayer", i);
            listOfSLayers.insert(slayer);
	//		std::cout << slayer << " ";
        }
    }
	//std::cout << std::endl;
    USet allLayers = {1, 2, 3, 4, 5};
    USet r;
	//std::cout << "r : ";
    for (auto x : allLayers) {
        if (listOfSLayers.count(x)) {
            r.insert(x);
	//		std::cout << x << " ";
        }
    }
	//std::cout << " (size : "<< r.size() << ")" << std::endl;
    return r.size() == 5;
}

int slc2wire(int sector, int layer, int component) {
    if (layer == 11) {
        return component - 1;
    } 
    else if (layer == 21) {
        return 47 + component - 1;
    } 
    else if (layer == 22) {
        return 47 + 56 + component - 1;
    } 
    else if (layer == 31) {
        return 47 + 56 + 56 + component - 1;
    } 
    else if (layer == 32) {
        return 47 + 56 + 56 + 72 + component - 1;
    } 
    else if (layer == 41) {
        return 47 + 56 + 56 + 72 + 72 + component - 1;
    } 
    else if (layer == 42) {
        return 47 + 56 + 56 + 72 + 72 + 87 + component - 1;
    } 
    else if (layer == 51) {
        return 47 + 56 + 56 + 72 + 72 + 87 + 87 + component - 1;
    } else {
        return -1; // not a ahdc wire
    }
}


int main(int argc, char const *argv[]) {

    auto start = std::chrono::high_resolution_clock::now();

    //test_linear_regression();
    
    /// --- Load files from options
    fOptions OPT({"-i", "-o", "-filtering"});
    OPT.LoadOptions(argc, argv);
    OPT.Show();

    std::vector<std::string> filenames = OPT.GetValues("-i");
    std::string output = OPT.GetValue("-o");

    TFile *f = new TFile(output.c_str(), "RECREATE");

    /// --- Histograms
    TH1D* h1_leadingEdgeTime = new TH1D("leadingEdgeTime", "leadingEdgeTime for wfType <= 2 and others ccdb cuts; leadingEdgeTime (ns); count", 100, 0, 1000);
    TH1D* h1_baseline = new TH1D("baseline", "baseline for wfType <= 2; baseline (ADC); count", 100, 0, 700);
    TH1D* h1_firstSample = new TH1D("firstSample", "s0; s0 (ADC); count", 400, 100, 500);
    TH1I* h1_wfType = new TH1I("wfType", "wfType all WF; wfType; count", 7, 0, 7);
    TH1D* h1_occ = new TH1D("occupancy", "occupancy; wire number; count [%]", 576, 0, 576);
    TH1D* h1_occ_after_cuts = new TH1D("occupancy_after_cuts", "occupancy after ccdb cuts; wire number; count [%]", 576, 0, 576);

    TH1D* h1_baseline_constant = new TH1D("baseline_constant", "baseline constant; baseline constant (ADC); count", 100, 0, 700);
    TH1D* h1_baseline_slope = new TH1D("baseline_slope", "baseline slope; baseline slope (ADC); count", 100, -150, 150);
    TH2D* h2_baseline_corr = new TH2D("baseline_corr", "baseline slope vs constant; constant (ADC); slope (ADC)", 50, 0, 4000, 50, -150, 150);
    TH2D* h2_baseline_vs_time = new TH2D("baseline_vs_time", "baseline slope vs leadingEdgeTime; leadingEdgeTime (ns); baseline slope (ADC)", 50, 0, 1000, 50, -150, 150);


    /// --- Physic events

    // electron
    TH1D* H1_electron_vz = new TH1D("electron_vz", "electron vertex; vz (cm); count", 100, -40, 25);
    TH1D* H1_electron_vz_nocut = new TH1D("electron_vz_nocut", "electron vertex; vz (cm); count", 100, -60, 45);
    TH1D* H1_electron_p = new TH1D("electron_p", "electron momentum; p (GeV); count", 100, 0, 10.6);
    TH1D* H1_electron_theta = new TH1D("electron_theta", "electron theta; #theta (deg); count", 100, 0, 40);
    TH1D* H1_electron_phi = new TH1D("electron_phi", "electron phi; #phi (deg); count", 100, 0, 360);

    // track
    TH1D* H1_track_vz = new TH1D("track_vz", "track vertex; vz (cm); count", 100, -25, 25);
    TH1D* H1_track_p = new TH1D("track_p", "track momentum; p (GeV); count", 100, 0, 1.0);
    TH1D* H1_track_theta = new TH1D("track_theta", "track theta; #theta (deg); count", 100, 0, 180);
    TH1D* H1_track_phi = new TH1D("track_phi", "track phi; #phi (deg); count", 100, 0, 360);
    TH1D* H1_track_nhits = new TH1D("track_nhits", "Number of hits per track; nhits; count", 17, 0, 17);
    TH1D* H1_track_chi2 = new TH1D("track_chi2", "chi2; chi2; count", 100, 0, 15);
    TH2D* H2_track_corr_p_dEdx = new TH2D("track_corr_p_dEdx", "track : dE/dx versus p; p (GeV); dE/dx", 50, 0, 2.0, 50, 0, 500);

    TH1D* H1_delta_vz = new TH1D("delta_vz", "delta vertex; #Delta vz (cm); count", 100, -16, 16);

    // --- hit
    TH1D* H1_hit_residual = new TH1D("hit_residual", "residual ; residual (mm); count", 100, -3, 3);
    TH1D* H1_hit_adc = new TH1D("hit_adc", "ADC; ADC; count", 100, 0, 10000); 
    TH1D* H1_hit_time = new TH1D("hit_time", "time; time (ns); count", 100, 0, 300);
    TH1D* H1_hit_leadingEdgeTime = new TH1D("hit_leadingEdgeTime", "leadingEdgeTime ; leadingEdgeTime (ns); count", 100, 200, 650);
    TH1D* H1_hit_tot = new TH1D("hit_tot", "timeOverThreshold ; ToT (ns); count", 100, 200, 700);
    TH2D* H2_hit_adc_vs_time = new TH2D("hit_adc_vs_time", "ADC vs time; ADC; time (ns)", 50, 0, 10000, 50, 0, 300);
    TH2D* H2_hit_adc_vs_leadingEdgeTime = new TH2D("hit_adc_vs_leadingEdgeTime", "ADC vs leadingEdgeTime; ADC; leadingEdgeTime (ns)", 50, 0, 10000, 50, 200, 650);
    TH2D* H2_hit_adc_vs_tot = new TH2D("hit_adc_vs_tot", "ADC vs ToT; ADC; ToT (ns)", 50, 0, 10000, 50, 250, 700);
    TH2D* H2_hit_time_vs_tot = new TH2D("hit_time_vs_tot", "time vs ToT; time (ns); toT (ns)", 50, 0, 300, 50, 200, 700);

    TH2D* H2_hit_slope_vs_adc_wfType0 = new TH2D("hit_slope_vs_adc_wfType0", "slope vs ADC for wfType = 0; ADC; slope (ADC/ns)", 50, 0, 4000, 50, 0, 20);

    TH2D* H2_hit_slope_vs_adc_allTypes = new TH2D("hit_slope_vs_adc_allTypes", "slope vs ADC all types; ADC; slope (ADC/ns)", 50, 0, 10000, 50, 0, 40);

    TH1D* H1_diff_adc_wfType0 = new TH1D("hit_diff_adc_wfType0", "#Delta ADC = raw ADC minus predicted ADC;#Delta ADC; count", 100, -400, 400);

    TH1D* H1_rising_time = new TH1D("h1_rising_time", "rising time based on the slope; time (ns); count", 100, 0, 700);
    TH1D* H1_delta_bin = new TH1D("h1_delta_bin", "#Delta bin = binSlopeMax - binMin; #Delta bin; count", 10, 0, 10);
    TH1D* H1_delta_bin_nozero = new TH1D("h1_delta_bin_nozero", "#Delta bin = binSlopeMax - binMin with binMin != 0; #Delta bin; count", 10, 0, 10);
    TH2D* H2_delta_bin_nozero_vs_slope = new TH2D("h1_delta_bin_nozero_vs_slope", "#Delta bin = binSlopeMax - binMin with binMin != 0 vs slope; #Delta bin; count", 20, 0, 20, 10, 0, 10);

    TH2D* H2_hit_new_tot_vs_adc = new TH2D("hit_new_tot_vs_adc", "ADC vs ToT; ADC; ToT (ns)", 50, 1800, 3200, 50, 400, 700);

    bool filtering = OPT.GetValue("-filtering") == "true";

    /// -- HIPO writer : filter events
    hipo::writer writer;

    std::string name = output + ".evts.txt";
    std::ofstream ofs(name.c_str());

    long unsigned int nevents =0;

    /// --- Loop over files
    int nfiles = 0;
    for (std::string filename : filenames) {
        /// --- Open files
        nfiles++;
        printf("> Open filename %d/%d: %s\n", nfiles, (int) filenames.size(), filename.c_str());
        hipo::reader  reader(filename.c_str());
        hipo::dictionary factory;
        reader.readDictionary(factory);

        if (nfiles == 1 && filtering) {
            writer.addDictionary(factory);
            std::string hipo_output = output;
            if (hipo_output.substr(hipo_output.size()-4, hipo_output.size()) == ".root") {
                hipo_output = hipo_output.substr(0, hipo_output.size()-4);
            }
            hipo_output += ".hipo";
            writer.open(hipo_output.c_str());
        }
        
        /// --- Bank definition
        hipo::bank  adcBank(factory.getSchema("AHDC::adc"));
        hipo::bank  wfBank(factory.getSchema("AHDC::wf"));
        hipo::bank  trackBank(factory.getSchema("AHDC::kftrack"));
        hipo::bank  hitBank(factory.getSchema("AHDC::hits"));
        hipo::bank  recBank(factory.getSchema("REC::Particle"));
        hipo::bank  evtBank(factory.getSchema("REC::Event"));
        hipo::event event;

        

        AhdcCCDB* cc = new AhdcCCDB("mysql://clas12reader@clasdb.jlab.org/clas12", 22098, "default", "no");

        /// --- Loop over events
        while( reader.next()){
            
            /// --- display progress Bar
            nevents++;
            if ((nevents % 1000 == 0) || ((int) nevents == reader.getEntries())) {
                progressBar(100.0*nevents/reader.getEntries());
            }

            /// --- load bank content for this event
            reader.read(event);
            event.getStructure(adcBank);
            event.getStructure(wfBank);
            event.getStructure(trackBank);
            event.getStructure(hitBank);
            event.getStructure(recBank);
            event.getStructure(evtBank);

            double startTime = evtBank.getFloat("startTime", 0);

            /// --- only look at waveforms
            for (int row = 0; row < wfBank.getRows(); row++) {

                std::vector<double> x(Npts), y(Npts);
                for (int i = 0; i < Npts; i++) {
                    char* entry = new char[50];
                    sprintf(entry, "s%d", i+1);
                    int adc = wfBank.getShort(entry, row);
                    x[i] = i;
                    y[i] = adc;
                    //printf("%s\n", entry);
                }

                std::vector<double> b = linear_regression(x,y);

                int wfType = adcBank.getShort("wfType", row);

                double leadingEdgeTime = adcBank.getFloat("leadingEdgeTime", row);
                double ped = adcBank.getFloat("ped", row);
                double amp = adcBank.getInt("ADC", row);

                int sector = wfBank.getByte("sector", row);
                int layer = wfBank.getByte("layer", row);
                int component = wfBank.getShort("component", row);
                double t0 = cc->get_t0(sector, layer, component).t0;

                double time = leadingEdgeTime - t0 - startTime;
                double tot = adcBank.getFloat("timeOverThreshold", row);

                h1_occ->Fill(slc2wire(sector, layer, component));

                if (time >= 0 && time <= 340 && ped >= 0 && ped <= 400 && tot >= 300 && tot <= 750 && amp >= 30 && wfType <= 2) {
                    h1_occ_after_cuts->Fill(slc2wire(sector, layer, component));
                }

                if (wfType <= 2 && ped >= 0 && ped <= 400 && tot >= 300 && tot <= 750 && amp >= 30){
                    h1_leadingEdgeTime->Fill(leadingEdgeTime);
                }

                if (wfType <= 2) {
                    h1_baseline->Fill(ped);
                }

                h1_wfType->Fill(wfType);
                h1_firstSample->Fill(wfBank.getShort("s1", row));
                h1_baseline_constant->Fill(b[0]);
                h1_baseline_slope->Fill(b[1]);
                h2_baseline_corr->Fill(b[0], b[1]);
                h2_baseline_vs_time->Fill(leadingEdgeTime, b[1]);

            } // end loop over wf rows


            /// --- Look at physic events

            /// --- Loop over electron
            for (int i = 0; i < recBank.getRows(); i++) {
                // Look for electrons
                if (recBank.getInt("pid", i) == 11) {
                    double vze = recBank.getFloat("vz", i) * Units::cm;
                    H1_electron_vz_nocut->Fill(vze);
                    {
                        double px = recBank.getFloat("px", i) * Units::GeV;
                        double py = recBank.getFloat("py", i) * Units::GeV;
                        double pz = recBank.getFloat("pz", i) * Units::GeV;
                        double p = sqrt(px*px + py*py + pz*pz);
                        double theta = acos(pz/p);
                        double phi = atan2(py, px);

                        H1_electron_p->Fill(p);
                        H1_electron_theta->Fill(theta / Units::deg); // read per degree to convert in degree
                        H1_electron_phi->Fill(phi > 0 ? phi / Units::deg : 360 + phi / Units::deg);
                        H1_electron_vz->Fill(vze);
                    }

                    /// --- Loop over track
                    for (int i = 0; i < trackBank.getRows(); i++) {
                        int nhits = trackBank.getInt("n_hits", i);
                        double chi2 = trackBank.getFloat("chi2", i);
                        int trackid = trackBank.getInt("trackid", i);
                        //if (nhits >= 7 && chi2 < 8) {
                        if (hasAHitOnAlllayers(trackid, hitBank) && chi2 < 8) {
                        //if (hasAHitOnAlllayers(trackid, hitBank)) {
                            double vz = trackBank.getFloat("z", i) * Units::mm;
                            double px = trackBank.getFloat("px", i) * Units::MeV;
                            double py = trackBank.getFloat("py", i) * Units::MeV;
                            double pz = trackBank.getFloat("pz", i) * Units::MeV;
                            double dEdx = trackBank.getFloat("dEdx", i) * Units::MeV/Units::mm;

                            double p = sqrt(px*px + py*py + pz*pz);
                            double theta = acos(pz/p);
                            double phi = atan2(py, px);

                            ofs << nevents << " ";

                            H1_track_p->Fill(p);
                            H1_track_theta->Fill(theta / Units::deg); // read per degree to convert in degree
                            H1_track_phi->Fill(phi > 0 ? phi / Units::deg : 360 + phi / Units::deg);
                            H1_track_nhits->Fill(nhits);
                            H1_track_chi2->Fill(chi2);
                            H1_track_vz->Fill(vz);
                            H2_track_corr_p_dEdx->Fill(p, dEdx / (Units::MeV/Units::mm));
                            H1_delta_vz->Fill(vze - vz);

                            // Loop over hit for this track
                            for (int j = 0; j < hitBank.getRows(); j++) {
                                if (hitBank.getInt("trackid", j) == trackid) {
                                    double residual = hitBank.getDouble("residual", j);
                                    double time = hitBank.getDouble("time", j);
                                    
                                    int adcRow = hitBank.getShort("id", j) - 1;
                                    //double adc = hitBank.getInt("adc", j);
                                    double raw_adc = adcBank.getInt("ADC", adcRow);
                                    double tot = adcBank.getFloat("timeOverThreshold", adcRow);
                                    double leadingEdgeTime = adcBank.getFloat("leadingEdgeTime", adcRow);
                                    int wfType = adcBank.getShort("wfType", adcRow);

                                    H1_hit_residual->Fill(residual);
                                    H1_hit_adc->Fill(raw_adc);
                                    H1_hit_time->Fill(time);
                                    H1_hit_leadingEdgeTime->Fill(leadingEdgeTime);
                                    H1_hit_tot->Fill(tot);

                                    H2_hit_adc_vs_time->Fill(raw_adc, time);
                                    H2_hit_adc_vs_leadingEdgeTime->Fill(raw_adc, leadingEdgeTime);
                                    H2_hit_adc_vs_tot->Fill(raw_adc, tot);
                                    H2_hit_time_vs_tot->Fill(time, tot);

                                    ///////////////////////////
                                    // pulse analysis
                                    ///////////////////////////
                                    TGraph * gr = new TGraph();
                                    for (int bin  = 0; bin < 20; bin++) {
                                        double s = wfBank.getShort(TString::Format("s%d",bin+1).Data(), adcRow);
                                        gr->AddPoint(bin*48.0, s);
                                    }
                                    TGraph* gr_slope = getSlopes(gr);
                                    // extract max slope
                                    int N = gr->GetN();
                                    double ymax = 0;
                                    int bin_slope_max = 0;
                                    for (int i = 0; i < N; i++) {
                                        //double x = gr_slope->GetPointX(i);
                                        double y = gr_slope->GetPointY(i);
                                        if (y > ymax) {
                                            ymax = y;
                                            bin_slope_max = i;
                                        }
                                    }

                                    double slope_max = ymax;
                                    
                                    H2_hit_slope_vs_adc_allTypes->Fill(raw_adc, slope_max);


                                    // extract min adc
                                    int binMin = bin_slope_max;
                                    double adcMin = gr_slope->GetPointY(bin_slope_max);
                                    for (int i = bin_slope_max; i >= 0; i--) {
                                        //double x = gr_slope->GetPointX(i);
                                        double y = gr_slope->GetPointY(i);
                                        if (y < adcMin) {
                                            adcMin = y;
                                            binMin = i;
                                        }
                                    }

                                    if (wfType == 0) {
                                        double predicted_adc = -28.753520 + 191.791679*slope_max;
                                        double delta_adc = raw_adc - predicted_adc;

                                        H2_hit_slope_vs_adc_wfType0->Fill(raw_adc, slope_max);
                                        H1_diff_adc_wfType0->Fill(delta_adc);
                                        H1_rising_time->Fill(raw_adc/slope_max);
                                        H1_delta_bin->Fill(bin_slope_max - binMin);
                                        if (binMin != 0) {
                                            H1_delta_bin_nozero->Fill(bin_slope_max - binMin);
                                            H2_delta_bin_nozero_vs_slope->Fill(slope_max, bin_slope_max - binMin);
                                        }

                                    }

                                    double ADC_LIMIT = 1800;
                                    if (raw_adc > ADC_LIMIT && raw_adc < 3500) {
                                        int N = gr->GetN();
                                        double half_amp = ADC_LIMIT/2;
                                        // simulate a saturated signal
                                        TGraph* gr_truncated = new TGraph();
                                        for (int i = 0; i < N; i++) {
                                            double x = gr->GetPointX(i);
                                            double y = gr->GetPointY(i);
                                            gr_truncated->AddPoint(x, std::min(y, ADC_LIMIT));
                                        }
                                        // extract time at half amplitude
                                        double t1 = -99;
                                        double t2 = -99;
                                        for (int i = 0; i < N-1; i++) {
                                            double x1 = gr->GetPointX(i);
                                            double y1 = gr->GetPointY(i);
                                            double x2 = gr->GetPointX(i+1);
                                            double y2 = gr->GetPointY(i+1);
                                            double a = (y1-y2)/(x1-x2);
                                            if (y1 < half_amp && y2 > half_amp) {
                                                t1 = x1 + (half_amp-y1)/a;
                                            }
                                            if (y1 > half_amp && y2 < half_amp) {
                                                t2 = x1 + (half_amp-y1)/a;
                                            }
                                        }
                                        if (t1 < 0 || t2 < 0) continue;
                                        double new_tot = t2-t1;
                                        H2_hit_new_tot_vs_adc->Fill(raw_adc, new_tot);

                                } // limited adc range 
                            } // hit macthing trackid
                        } // loop over hits
                    } // tracks
                } // loop over trakcs
            } // pid == 1 
            }// rec::particle
        } // end loop over events
    } // end loop over files

    if (filtering) {
        writer.close();
        writer.showSummary();
    }

    ofs.close();



    // Save
    f->cd();
    {
        // --- track
        TDirectory * all_dir = f->mkdir("all_waveforms");
        all_dir->cd();
        h1_leadingEdgeTime->Write(h1_leadingEdgeTime->GetName());
        h1_wfType->Write(h1_wfType->GetName());
        h1_baseline->Write(h1_baseline->GetName());
        h1_firstSample->Write(h1_firstSample->GetName());
        h1_baseline_constant->Write(h1_baseline_constant->GetName());
        h1_baseline_slope->Write(h1_baseline_slope->GetName());
        h2_baseline_corr->Write(h2_baseline_corr->GetName());
        h2_baseline_vs_time->Write(h2_baseline_vs_time->GetName());

        h1_occ->Scale(100.0/nevents);
        h1_occ_after_cuts->Scale(100.0/nevents);
        h1_occ->Write(h1_occ->GetName());
        h1_occ_after_cuts->Write(h1_occ_after_cuts->GetName());
        
        TCanvas* c = new TCanvas();
        h1_occ->Draw("hist");
        h1_occ_after_cuts->Draw("hist sames");

        c->Update();

        h1_occ->SetLineColor(kBlue-2);
        h1_occ_after_cuts->SetLineColor(kRed);

        TPaveStats *st1 = (TPaveStats*)h1_occ->FindObject("stats");
        TPaveStats *st2 = (TPaveStats*)h1_occ_after_cuts->FindObject("stats");

        if (st1 != nullptr && st2 != nullptr) {
            st1->SetTextColor(kBlue-2);
            st1->SetLineColor(kBlue-2);

            st2->SetTextColor(kRed);
            st2->SetLineColor(kRed);
        }

        

        c->Update();
        c->Write("h1_occ_combined");
    }
    

    {
        // --- track
        TDirectory * track_dir = f->mkdir("track");
        track_dir->cd();
        H1_track_vz->Write(H1_track_vz->GetName());
        H1_track_p->Write(H1_track_p->GetName());
        H1_track_theta->Write(H1_track_theta->GetName());
        H1_track_phi->Write(H1_track_phi->GetName());
        H1_track_nhits->Write(H1_track_nhits->GetName());
        H1_track_chi2->Write(H1_track_chi2->GetName());
        H2_track_corr_p_dEdx->Write(H2_track_corr_p_dEdx->GetName());
        H1_delta_vz->Write(H1_delta_vz->GetName());
        H1_hit_residual->Write(H1_hit_residual->GetName());   

        // --- electron
        TDirectory * electron_dir = f->mkdir("electron");
        electron_dir->cd();
        H1_electron_vz->Write(H1_electron_vz->GetName());
        H1_electron_vz_nocut->Write(H1_electron_vz_nocut->GetName());
        H1_electron_p->Write(H1_electron_p->GetName());
        H1_electron_theta->Write(H1_electron_theta->GetName());
        H1_electron_phi->Write(H1_electron_phi->GetName());

        // --- AHDC::adc
        TDirectory * adc_dir = f->mkdir("time_versus_adc");
        adc_dir->cd();

        H1_hit_adc->Write(H1_hit_adc->GetName()); 
        H1_hit_time->Write(H1_hit_time->GetName()); 
        H1_hit_leadingEdgeTime->Write(H1_hit_leadingEdgeTime->GetName()); 
        H1_hit_tot->Write(H1_hit_tot->GetName());
        H2_hit_adc_vs_time->Write(H2_hit_adc_vs_time->GetName());
        H2_hit_adc_vs_leadingEdgeTime->Write(H2_hit_adc_vs_leadingEdgeTime->GetName());
        H2_hit_adc_vs_tot->Write(H2_hit_adc_vs_tot->GetName());
        H2_hit_time_vs_tot->Write(H2_hit_time_vs_tot->GetName());

        H2_hit_slope_vs_adc_wfType0->Write(H2_hit_slope_vs_adc_wfType0->GetName());
        H1_rising_time->Write(H1_rising_time->GetName());
        H1_delta_bin->Write(H1_delta_bin->GetName());
        H1_delta_bin_nozero->Write(H1_delta_bin_nozero->GetName());
        H2_delta_bin_nozero_vs_slope->Write(H2_delta_bin_nozero_vs_slope->GetName());

        H2_hit_slope_vs_adc_allTypes->Write(H2_hit_slope_vs_adc_allTypes->GetName());

        H1_diff_adc_wfType0->Write(H1_diff_adc_wfType0->GetName());
        
        H2_hit_new_tot_vs_adc->Write(H2_hit_new_tot_vs_adc->GetName());
    }

    /// --- post processing
    if (f->cd("time_versus_adc")) {
        f->mkdir("time_versus_adc/fits");
    }
    TH2D* h2 = (TH2D*) H2_hit_slope_vs_adc_wfType0->Clone("adc_vs_slopemax");
    TGraphErrors* gr = new TGraphErrors();
    int nbins = h2->GetXaxis()->GetNbins();
    int step = 5;
    int bin = 4;
    while (bin < nbins && bin < nbins-3*step) {
        int binSup = std::min(bin+step, nbins);
        TH1D* h_tmp = h2->ProjectionY(TString::Format("h_tmp_%d-%d", bin, binSup).Data(), bin, binSup);
        // fit
        h_tmp->Fit("gaus", "RQ", "", h_tmp->GetMean() - 2*h_tmp->GetStdDev(), h_tmp->GetMean() + 2*h_tmp->GetStdDev());
        TF1 *gaus = h_tmp->GetFunction("gaus");
        double mean = gaus->GetParameter("Mean");
        double sigma = gaus->GetParameter("Sigma");
        // data
        double xinf = h2->GetXaxis()->GetBinCenter(bin);
        double xsup = h2->GetXaxis()->GetBinCenter(binSup);
        double xval = 0.5*(xinf+xsup);
        //double yval = h_tmp->GetMaximum();
        // save
        gr->AddPointError(xval, mean, 0, sigma);
        if (f->cd("time_versus_adc/fits")) 
            h_tmp->Write(h_tmp->GetName());
        // go to next bin
        bin += step;
    }

    if (f->cd("time_versus_adc")) {
        TCanvas* c = new TCanvas();
        h2->Draw("colz");
        h2->SetStats(0);
        gr->SetMarkerColor(kBlack);
        gr->SetMarkerStyle(21);
        gr->SetMarkerSize(2);
        gr->SetLineWidth(3);
        gr->SetLineColor(kBlack);
        gr->Draw("same pe");
        // fit
        gr->Fit("pol1","R","", 0, 4000);
        TF1* fn = gr->GetFunction("pol1");
        fn->SetLineWidth(3);
        TText text;
        text.SetTextSize(0.035);
        double p0 = fn->GetParameter(0);
        double p1 = fn->GetParameter(1);
        text.DrawText(250, 18, TString::Format("slope = %lf + %lf*ADC", p0, p1).Data());
        text.DrawText(250, 16, TString::Format("ADC = %lf + %lf*slope", -p0/p1, 1/p1).Data());
        c->Write("hit_slope_vs_adc_wfType0_fitted");
    }



    f->Close();
    printf("> Output file created : %s\n", output.c_str());
    
    // End of the program
    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration<double>(end - start);
    printf("\033[1m * time elapsed : %lf seconds\033[0m\n", elapsed.count());
    return 0;

}
