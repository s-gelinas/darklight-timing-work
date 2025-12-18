#include <TFile.h>
#include <TH2F.h>
#include <TGraph.h>
#include <TF1.h>
#include <fstream>
#include <vector>
#include <string>
#include <iostream>
#include <TCanvas.h>
#include <TLegend.h>

struct PulseID {
    std::string gem;
    std::string plane;
    int apv;
    int waveform;
};

struct PulseShape {
    double A, mu, sigma, alpha;
};


bool extract_pulse(const std::string& filename, const PulseID& id, PulseShape& out, double t0_fraction, TGraph* out_raw = nullptr, TF1** out_fit = nullptr, TGraph* out_normalized = nullptr, double* out_chi2ndf = nullptr){
    
    TFile* file = TFile::Open(filename.c_str(), "READ");
    if (!file || file->IsZombie()) return false;

    std::string path = id.gem + "/" + id.plane + "/APV" + std::to_string(id.apv) + "/wave_" + std::to_string(id.waveform);

    TH2D* wave = dynamic_cast<TH2D*>(file->Get(path.c_str()));
    if (!wave) return false;

    int n_chan = wave->GetNbinsX();
    int n_samp = wave->GetNbinsY();

    int peak_chan = -1;
    double max_sum = -1;

    for (int c = 2; c <= n_chan - 1; ++c) { // skip first and last channels as they are noisy (not real hits)
        double sum = 0;
        for (int s = 1; s <= n_samp; ++s)
            sum += wave->GetBinContent(c,s);
        if (sum > max_sum) {
            max_sum = sum;
            peak_chan = c;
        }
    }

    if (peak_chan < 0) return false;

    
    TGraph graph(n_samp);
    double max_adc = -1;
    int s_max_adc = -1;
    for (int s = 0; s < n_samp; ++s) {
        double adc = wave->GetBinContent(peak_chan, s+1);
        if (adc > max_adc){
            max_adc = adc;
            s_max_adc = s;
        }
        graph.SetPoint(s, s, adc);
    }

    TF1* fit = new TF1("fit", "[0]*exp(-0.5*((x-[1])/[2])**2)*(1+TMath::Erf([3]*(x-[1])/(sqrt(2)*[2])))", -7, 5);

    fit->SetParameters(max_adc/2, s_max_adc, 4.0, 4.0);
    graph.Fit(fit, "RQ0");
    double chi2 = fit->GetChisquare();
    double ndf  = fit->GetNDF();
    double chi2ndf = (ndf > 0 ? chi2 / ndf : 9999);

    if (out_chi2ndf)
        *out_chi2ndf = chi2ndf;

    // return false if the fit is bad
    if (chi2ndf > 0.0005) return false;

    if (out_raw) {
        *out_raw = graph;
    }

    if (out_fit) {
        *out_fit = fit;
    }

    double A   = fit->GetParameter(0);
    double mu  = fit->GetParameter(1);
    double sigma = fit->GetParameter(2);
    double alpha = fit->GetParameter(3);

    // find start of pulse (time charge hits readout board)
    double t_peak = fit->GetMaximumX();
    double A_peak = fit->Eval(t_peak);
    double t_0 = fit->GetX(t0_fraction*A_peak, -7, t_peak);

    // normalize
    fit->SetNpx(1000);
    double peak_val = fit->GetMaximum(mu - 5*sigma, mu + 5*sigma); // normalize to peak value of 1

    double* x = graph.GetX();
    double* y = graph.GetY();

    out.A     = A / peak_val;
    out.mu    = mu - t_0;
    out.sigma = sigma;
    out.alpha = alpha;

    if (out_normalized) {
        double xmin = 0; // t0];
        double xmax = 15; //x[graph.GetN()-1] * 2;

        TF1* f_norm = new TF1("f_norm", "[0]*exp(-0.5*((x-[1])/[2])**2)*(1 + TMath::Erf([3]*(x-[1])/(sqrt(2)*[2])))", xmin, xmax);

        f_norm->SetParameters(out.A, out.mu, out.sigma, out.alpha);

        int npts = 200;
        TGraph norm_graph(npts);
        for (int i=0; i<npts; i++) {
            double x = xmin + i*(xmax - xmin)/(npts-1);
            norm_graph.SetPoint(i, x, f_norm->Eval(x));
        }
        *out_normalized = norm_graph;
        delete f_norm;
    }

    file->Close();
    return true;
};



int main(){
    std::string filename = "DLrun_002640_reco.root";
    /*
    // manual list of pulses to use. could automate but I want to check pulse shapes by hand
    std::vector<PulseID> selected = {
        {"GEM Left Bottom","x",0,1},
        {"GEM Left Bottom","x",0,2},
        {"GEM Left Bottom","x",0,3},
        {"GEM Left Bottom","x",0,4},
        {"GEM Left Bottom","x",0,5},
        {"GEM Left Bottom","x",0,6},
        {"GEM Left Bottom","x",0,7},
        {"GEM Left Bottom","x",0,8},
        {"GEM Left Bottom","x",0,9},
    };
    */

    double t0_fraction = 0.01; //fraction of peak pulse value at which to align start of pulses

    std::vector<PulseShape> table;
    std::vector<TGraph> raw_plots;
    std::vector<TF1*> fits;
    std::vector<TGraph> normalized_plots;

    /*
    for (auto& id : selected) {
        PulseShape p;
        TGraph g_raw, g_norm;
        TF1* fit = nullptr;
        if (extract_pulse(filename, id, p, t0_fraction, &g_raw, &fit, &g_norm)){
            table.push_back(p);
            raw_plots.push_back(g_raw);
            normalized_plots.push_back(g_norm);
            fits.push_back(fit);
        }
    }
    */

    std::vector<PulseID> selected;
    std::vector<double> selected_chi2ndf;
    int n_APV_x = 8, n_APV_y = 5;

    for (auto& gem : {"GEM Left Bottom", "GEM Left Top"}) {
        for (auto& plane : {"x", "y"}) {
            int n_APV = (plane == "x") ? n_APV_x : n_APV_y;
            for (int apv = 0; apv < n_APV; apv++) {
                for (int w = 1; w < 9; w++) {   
                    PulseID id{gem, plane, apv, w};
                    PulseShape p; 
                    TGraph g_raw, g_norm;
                    TF1* fit = nullptr;
                    double chi2ndf;

                    if (extract_pulse(filename, id, p, t0_fraction, &g_raw, &fit, &g_norm, &chi2ndf)){
                        table.push_back(p);
                        raw_plots.push_back(g_raw);
                        normalized_plots.push_back(g_norm);
                        fits.push_back(fit);
                        selected.push_back(id);
                        selected_chi2ndf.push_back(chi2ndf);
                    }
                }
            }
        }
    }

    // output header
    std::ofstream hout("pulse_lookup.h");

    hout << "struct PulseShape {\n";
    hout << "    double A;\n";
    hout << "    double mu;\n";
    hout << "    double sigma;\n";
    hout << "    double alpha;\n";
    hout << "};\n\n";

    hout << "const PulseShape pulse_table[] = {\n";

    for (auto i = 0; i < table.size(); ++i) {
        const auto& p = table[i];
        hout << "    {" << p.A << ", " << p.mu << ", " << p.sigma << ", " << p.alpha << "}";
        if (i + 1 < table.size())
            hout << ",";
    hout << "\n";
    }

    hout << "};";


    // plot raw and normalized graphs

    int n = raw_plots.size();
    int ncols = 10; 
    int nrows = (n + ncols - 1) / ncols;

    TCanvas c1("c1", "Raw waveforms", 600 * ncols, 400 * nrows);
    c1.Divide(ncols, nrows);
    bool first = true;

    for (int i = 0; i < n; ++i) {
        c1.cd(i+1);
        TGraph& g = raw_plots[i];
        g.SetMarkerStyle(20);
        g.SetMarkerSize(0.5);
        const PulseID& id = selected[i];
        g.SetTitle(Form("Raw: %s/%s/APV%d/wave_%d;Sample;ADC", id.gem.c_str(), id.plane.c_str(), id.apv, id.waveform));
        g.Draw("APL");

        if (fits[i]) {
            fits[i]->SetLineColor(kRed);
            fits[i]->Draw("SAME");

            TLegend* leg = new TLegend(0.3, 0.13, 0.7, 0.3);
            leg->SetFillColor(0);
            leg->SetBorderSize(0);
            leg->SetTextSize(0.05);
            leg->AddEntry((TObject*)0, Form("A = %.2f", fits[i]->GetParameter(0)), "");
            leg->AddEntry((TObject*)0, Form("mu = %.2f", fits[i]->GetParameter(1)), "");
            leg->AddEntry((TObject*)0, Form("sigma = %.2f", fits[i]->GetParameter(2)), "");
            leg->AddEntry((TObject*)0, Form("alpha = %.2f", fits[i]->GetParameter(3)), "");
            leg->AddEntry((TObject*)0, Form("chi2ndf = %.5f", selected_chi2ndf[i]), "");
            leg->Draw();
        }
    }

    c1.SaveAs("plots/raw_waveforms.png");

    TCanvas c2("c2", "Normalized waveforms", 600 * ncols, 400 * nrows);
    c2.Divide(ncols, nrows);

    for (int i = 0; i < n; ++i){
        c2.cd(i+1);
        TGraph& g = normalized_plots[i];
        const PulseID& id = selected[i];
        g.SetTitle(Form("Normalized: %s/%s/APV%d/wave_%d;Sample;Normalized ADC", id.gem.c_str(), id.plane.c_str(), id.apv, id.waveform));
        g.Draw("AL");

        TLegend* leg = new TLegend(0.7, 0.7, 0.9, 0.88);
        leg->SetFillColor(0);
        leg->SetBorderSize(0);
        const PulseShape& p = table[i];
        leg->AddEntry((TObject*)0, Form("A = %.2f", p.A), "");
        leg->AddEntry((TObject*)0, Form("mu = %.2f", p.mu), "");
        leg->AddEntry((TObject*)0, Form("sigma = %.2f", p.sigma), "");
        leg->AddEntry((TObject*)0, Form("alpha = %.2f", p.alpha), "");
        leg->Draw();
    }

    c2.SaveAs("plots/normalized_waveforms.png");

};