#include <TFile.h>
#include <TH2D.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <iostream>
#include <string>
#include <TLegend.h>


void plot_waveforms(const std::string filename, const std::string gem, const std::string plane, int n_APV, int wave) {
    gStyle->SetTitleSize(0.06, "XYZ");
    gStyle->SetLabelSize(0.05, "XYZ");
    gStyle->SetLegendTextSize(0.06);
    gStyle->SetTitleOffset(0.9, "XY");
    gStyle->SetLineWidth(3);          
    gStyle->SetMarkerSize(2.0);
    
    TFile* file = TFile::Open(filename.c_str(), "READ");

    int width  = (n_APV == 8) ? 3600 : 2700;  // wider for 8-panel case
    int height = 1800;
    TCanvas* c = new TCanvas("c", Form("%s %s Waveforms", gem.c_str(), plane.c_str()), width, height);

    int nRows = 2;
    int nCols = (n_APV == 8) ? 4 : 3;
    c->Divide(nCols, nRows);
    int n_side = 2;  // number of neighboring channels to check on each side

    for (int apv = 0; apv < n_APV; ++apv) {
        std::string hist_path = gem + "/" + plane + "/APV" + std::to_string(apv) + "/wave_" + std::to_string(wave);
        TH2D* wave = dynamic_cast<TH2D*>(file->Get(hist_path.c_str())); // wave stores values from last event

        int n_chan = wave->GetNbinsX();
        int n_samp = wave->GetNbinsY();

        // Find the peak channel
        int peak_chan = -1;
        double max_ADC = -1;
        double max_y = -1;

        for (int c = 2; c <= n_chan - 1; ++c) { // skip first and last channels
            double total_ADC = 0;
            for (int s = 1; s <= n_samp; ++s){
                double adc = wave->GetBinContent(c, s);
                total_ADC += adc;
                if (adc > max_y) max_y = adc;
            }
            if (total_ADC > max_ADC) {
                max_ADC = total_ADC;
                peak_chan = c;
            }
        }

        c->cd(apv + 1);
        gPad->SetLeftMargin(0.15);   // space for Y-axis labels
        gPad->SetBottomMargin(0.15); 
        TLegend* leg = new TLegend(0.18, 0.74, 0.33, 0.89);
        leg->SetBorderSize(0);
        leg->SetFillColorAlpha(kWhite, 0.8);

        bool first_graph = true;

        // Flags so each legend entry appears once
        bool added_peak = false;
        bool added_pm1  = false;
        bool added_pm2  = false;

        for (int offset = -n_side; offset <= n_side; ++offset) {
            int chan = peak_chan + offset;
            if (chan < 1 || chan > n_chan) continue;

            TGraph* graph = new TGraph(n_samp);
            for (int s = 1; s <= n_samp; ++s) {
                double sample = wave->GetYaxis()->GetBinCenter(s);
                double adc = wave->GetBinContent(chan, s);
                graph->SetPoint(s - 1, sample, adc);
            }

            int color;
            if (offset == 0) {
                color = kRed;       // peak channel
            } else if (std::abs(offset) == 1) {
                color = kBlack;     // immediate neighbors
            } else if (std::abs(offset) == 2) {
                color = kGray;      // next neighbors
            } else {color = kBlue;}

            graph->SetLineColor(color);
            graph->SetMarkerStyle(20);
            graph->SetMarkerColor(color);

            if (first_graph) {
                graph->SetTitle(Form("APV%d (peak chan %d);Sample;ADC value",
                                     apv, peak_chan - 1));
                graph->GetYaxis()->SetRangeUser(0, 1.1 * max_y);
                graph->Draw("APL");
                first_graph = false;
            } else {
                graph->Draw("PL SAME");
            }

            // --- Add legend entry only once per category ---
            if (offset == 0 && !added_peak) {
                leg->AddEntry(graph, "Peak channel", "lpf");
                added_peak = true;
            } 
            else if (std::abs(offset) == 1 && !added_pm1 && added_peak) {
                leg->AddEntry(graph, "Peak #pm 1", "lpf");
                added_pm1 = true;
            } 
            else if (std::abs(offset) == 2 && !added_pm2 && added_pm1) {
                leg->AddEntry(graph, "Peak #pm 2", "lpf");
                added_pm2 = true;
            }
        }

        leg->Draw();
    }

    // save plot
    std::string save_name = Form("plots/simulation_DL_data/adc_vs_sample/wave_%d/%s_%s_waveforms.png", wave, gem.c_str(), plane.c_str());
    std::replace(save_name.begin(), save_name.end(), ' ', '_');
    c->SaveAs(save_name.c_str());

    file->Close();
    delete c;
}


int main() {
    std::string filename = "reco_DL_data.root";

    std::vector<std::string> gems = {
        "GEM Left Bottom", "GEM Left Top",
        "GEM Right Bottom", "GEM Right Top"
    };

    std::vector<std::string> planes = {"x", "y"};
    
    int n_APV_x = 8;
    int n_APV_y = 5;

    for (int wave = 1; wave <= 4; ++wave) {
        for (auto gem : gems) {
            for (auto plane : planes) {
                int n_APV = (plane == "x") ? n_APV_x : n_APV_y;
                plot_waveforms(filename, gem, plane, n_APV, wave);
            }
        }
    }

    return 0;
}
