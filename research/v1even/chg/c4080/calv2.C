// ----------- Bins settings ----------
const int Na = 5;   // number of pTa bins
const int Nb = 14;  // number of pTb bins

double ptb0[Nb+1] = {0.2,0.3,0.4,0.5,0.6,0.8,1.0,1.2,1.4,1.6,1.8,2.0,2.2,2.5,3.0}; //z
double pta0[Na+1] = {0.4,0.8,1.2,1.8,2.6,3.5}; //Y
// -----------------------------------

double v11[Na][Nb] = {0.0};
double errv[Na][Nb] = {0.0};
double ptbcenter[Nb] = {0.0};
double ptacenter[Na] = {0.0};


void calculatev11();
void doFit();

//Final Call to run all the functions and give me result! 
void calv2() {
  calculatev11();
  doFit();
}



void calculatev11() {
 
  // Open input file
  TFile *fin = TFile::Open("../QM_19_GeV_chg_hadrons.root","READ");
  if (!fin || fin->IsZombie()) { cout<<"File not found\n"; return; }
  
  TH3F *hsame = (TH3F*) fin->Get("Same_3");
  TH3F *hmix  = (TH3F*) fin->Get("Mixed_3");
  if (!hsame || !hmix) { cout<<"Histograms not found\n"<<endl;}
  
  TH3F *hsame5 = (TH3F*) fin->Get("Same_2");
  TH3F *hmix5 = (TH3F*) fin->Get("Mixed_2");
  if (!hsame5 || !hmix5) { cout<<"Histograms not found\n"<<endl;}
  
  TH3F *hsame4 = (TH3F*) fin->Get("Same_1");
  TH3F *hmix4 = (TH3F*) fin->Get("Mixed_1");
  if (!hsame4 || !hmix4) { cout<<"Histograms not found\n"<<endl;}
  
  TH3F *hsame3 = (TH3F*) fin->Get("Same_0");
  TH3F *hmix3 = (TH3F*) fin->Get("Mixed_0");
  if (!hsame3 || !hmix3) { cout<<"Histograms not found\n"<<endl;}
  

  hsame->Add(hsame5,1);
  hsame->Add(hsame4,1);
  hsame->Add(hsame3,1);

  
   hmix->Add(hmix5,1);
         hmix->Add(hmix4,1);
          hmix->Add(hmix3,1);
  
  //Reference Mean
  for(int i= 0; i<Na; i++){
    TH1D*proja = hsame->ProjectionY();
    proja->GetXaxis()->SetRangeUser(pta0[i], pta0[i+1]);
    ptacenter[i] = proja->GetMean();
    cout<<"Pta0["<<i<<"]"<<"  "<<ptacenter[i]<<endl;
  }

  cout<<endl;
  
  
  //target mean
  for(int i= 0; i<Nb; i++){
    TH1D*projb = hsame->ProjectionZ();
    projb->GetXaxis()->SetRangeUser(ptb0[i], ptb0[i+1]);
    ptbcenter[i] = projb->GetMean();
    cout<<"Ptb0["<<i<<"]"<<"  "<<ptbcenter[i]<<endl;
  }
  
  //TFile*sm = new TFile("same-mix.root", "RECREATE");
  
  // Loop over reference particle pT (y axis in your histogram)
  for (int ia=0; ia<Na; ia++) {
    double y1 = hsame->GetYaxis()->FindBin(pta0[ia]+1e-6);
    double y2 = hsame->GetYaxis()->FindBin(pta0[ia+1]-1e-6);
    
    // Loop over target particle pT (z axis)
    for (int ib=0; ib<Nb; ib++) {
      double z1 = hsame->GetZaxis()->FindBin(ptb0[ib]+1e-6);
      double z2 = hsame->GetZaxis()->FindBin(ptb0[ib+1]-1e-6);
      
      // Set ranges and project
      hsame->GetYaxis()->SetRange(y1,y2);
      hmix ->GetYaxis()->SetRange(y1,y2);
      hsame->GetZaxis()->SetRange(z1,z2);
      hmix ->GetZaxis()->SetRange(z1,z2);
      
      TH1D *h_same = hsame->ProjectionX("h_same", y1, y2, z1, z2);
      TH1D *h_mix  = hmix ->ProjectionX("h_mix",  y1, y2, z1, z2);

      //      sm->cd();
      //h_same->Write();
      //h_mix->Write();
      
      double num=0, den=0;
      double numVar=0, denVar=0;
      
      double entriesSame = h_same->GetEntries();
      double entriesMix  = h_mix ->GetEntries();
      if (entriesSame==0 || entriesMix==0) continue;
      
      for (int ibin=1; ibin<=h_same->GetNbinsX(); ibin++) {
	double phi = h_same->GetXaxis()->GetBinCenter(ibin);
	
	double s  = h_same->GetBinContent(ibin) / entriesSame;
	double m  = h_mix ->GetBinContent(ibin) / entriesMix;
	double se = h_same->GetBinError(ibin)/entriesSame;
	double me = h_mix->GetBinError(ibin)/entriesMix;
	
	if (m<=0) continue;
	
	double w  = s/m;
	double we = sqrt(pow(se/m,2) + pow(s*me/(m*m),2)); // error on w
	
	num    += w * cos(phi);
	den    += w;
	numVar += pow(cos(phi)*we,2);
	denVar += pow(we,2);
      }
      
      if (den>0) {
	v11[ia][ib] = num/den;
	double sigmaNum = sqrt(numVar);
	double sigmaDen = sqrt(denVar);
	errv[ia][ib] = fabs(v11[ia][ib]) * sqrt(pow(sigmaNum/num,2) + pow(sigmaDen/den,2));
      } else {
	v11[ia][ib] = 0;
	errv[ia][ib] = 0;
      }
      
      delete h_same;
      delete h_mix;

      //To print v11 values for each reference and bins
      cout<<"ia="<<ia<<" ib="<<ib<<" V11="<<v11[ia][ib]<<" +- "<<errv[ia][ib]<<endl;
    }
  }
  //sm->Close();
  fin->Close();
}

//End of Calculation of v11

/*
  I have to plot v1b vs ptb.
  the formula v11 = v1a. v1b - k . pta .ptb
  
  so I am using parameter for v1b and calculating v1a in a recursive way:
  model->        v1a = v11 + k.pta.ptb/ v1b
  
  taking Nb number of parameters for v1b, I am setting up or changing v1a for one reference pt bin.
  
  ptacenters are for reference bins and ptbcenters are for target pt bin.
  
  so I setup 3 functions, computev1a, model and chi2.
  
*/


std::vector<double> chi2_history;

//Model
double ModelV11(double v1a, double v1b, double pta, double ptb, double K) {
  return v1a * v1b - K * pta * ptb;
}
//Recursive Method to find V1b using V1a
void ComputeV1a(double* v1a, const double* v1b, double K) {
  for (int i = 0; i < Na; i++) {
    double num = 0, den = 0;
    for (int j = 0; j < Nb; j++) {
      if (errv[i][j] <= 0) continue;
      double w = 1.0/(errv[i][j]*errv[i][j]);
      double d = v11[i][j] + K*ptacenter[i]*ptbcenter[j];
      num += w*v1b[j]*d;
      den += w*v1b[j]*v1b[j];
    }
    v1a[i] = (den > 0) ? num/den : 0.0;
  }
}

// chi2 function
double ComputeChi2(const double* v1a, const double* v1b, double K) {
  double chi2=0.0;
  for (int i = 0; i < Na; i++) {
    for (int j = 0; j < Nb; j++) {      
      if (errv[i][j] <= 0) continue;
      double model = ModelV11(v1a[i], v1b[j], ptacenter[i], ptbcenter[j], K);
      double diff  = v11[i][j] - model;
      chi2 += (diff * diff) / (errv[i][j] * errv[i][j]);      
    }
  }
  return chi2;
}

// ------------------ MINUIT FCN ------------------
void fcn(Int_t& npar, Double_t* grad, Double_t& f, Double_t* par, Int_t iflag) {
  double v1b[Nb];
  for (int j = 0; j < Nb; j++) v1b[j] = par[j];
  double K = par[Nb];
  
  double v1a[Na];
  ComputeV1a(v1a, v1b, K);
  
  f = ComputeChi2(v1a, v1b, K);
  chi2_history.push_back(f);
}

// ------------------ MAIN FIT ------------------
void doFit() {
  //==============================================================//
  //              MINUIT FIT: v1b parameters + K constant          //
  //==============================================================//
  
  
	Double_t arglist[2] = {10000, 0.01};
	Int_t ierflg = 0;

	
  // Create Minuit instance with (Nb + 1) parameters
  TMinuit *gMinuit = new TMinuit(Nb + 1);
  gMinuit->SetFCN(fcn);   // Set user-defined chi-square (fcn) function
   
  //==============================================================//
  //               Define fit parameters and limits                //
  //==============================================================//
  //define parameters: v1b[j] + K
  for (int j = 0; j < Nb; j++) {
      double initialValue = -0.03;

        //if (j == 3) initialValue = -0.0035;
         // if (j == 4) initialValue = -0.0028;
      gMinuit->DefineParameter(
          j,
          Form("v1b[%d]", j),
          initialValue,
          0.001,
          -0.03,
          0.29
      );
  }
 //  gMinuit->FixParameter(3);
  //gMinuit->FixParameter(4);
  //-0.001, 1e-4, -0.03, 0.06); -0.001, 1e-3, -0.03, 0.06 ........-0.001, 1e-3, -0.06, 0.06
  gMinuit->DefineParameter(Nb, "K", 0.01, 0.0001, 0.0, 0.03); //-0.0015, 1e-5, -0.1, 0.1


  
 // gMinuit->mnexcm("MIGRAD", arglist, 2, ierflg);

  cout << "MIGRAD status = " << ierflg << endl;
  gMinuit->Migrad();
  
  //==============================================================//
  //                   Extract fitted parameters                   //
  //==============================================================//
  double par[Nb + 1], v1er[Nb + 1];
  
  for (int j = 0; j <= Nb; j++) {
    gMinuit->GetParameter(j, par[j], v1er[j]);
  }
  
  // Separate parameter results
  double v1b_best[Nb], v1b_errv[Nb];
  for (int j = 0; j < Nb; j++) {
    v1b_best[j] = par[j];
    v1b_errv[j]  = v1er[j];
  }
  
  double K_best = par[Nb];
  double K_best_err = v1er[Nb];
  //==============================================================//
  //                 Compute derived quantities                    //
  //==============================================================//
  double v1a_best[Na];
  ComputeV1a(v1a_best, v1b_best, K_best);
  
  int ndata = Na * Nb;
  int npar  = Nb + 1;
  int ndf   = ndata - npar;
  double chi2 = ComputeChi2(v1a_best, v1b_best, K_best);
  
  //==============================================================//
  //                    Print final results                        //
  //==============================================================//
  cout << "############################################################" << endl;
  cout << "###                 Final Fit Results                   ###" << endl;
  cout << "############################################################" << endl;
  
  cout << "Chi2   = " << chi2  << endl;
  cout << "ndf    = " << ndf   << endl;
  cout << "Chi2/ndf = " << chi2 / ndf << endl;
  cout << "----------------------------------------" << endl;

  Double_t amin, edm, errdef;
  Int_t nvpar, nparx, icstat;
  
  gMinuit->mnstat(amin, edm, errdef, nvpar, nparx, icstat);
  
  std::cout << "Chi2 = " << amin << std::endl;
  std::cout << "EDM  = " << edm << std::endl;
  std::cout << "ErrDef = " << errdef << std::endl;
  std::cout << "Status = " << icstat << std::endl;
  
  
  for (int j = 0; j < Nb; j++) {
    cout << Form("v1b[%d] = % .6f ± % .6f", j, v1b_best[j], v1b_errv[j]) << endl;
  }
  cout<<"K"<<" =>  "<<K_best <<"+-"<<"  "<<K_best_err<<endl;
  cout << "############################################################" << endl;
  
  
  // ---------------- PLOT v1evena (ptb) ----------------
  TFile*fo = new TFile("v1_chg_19.root","RECREATE");

  TLine *line = new TLine(0.1, 0.0,2.9, 0.0); // from (xMin,0) to (xMax,0)
  line->SetLineStyle(2);   // dashed
  line->SetLineColor(kBlack);
  line->SetLineWidth(1);

  TLegend *l1 = new TLegend(0.30,0.75,0.62,0.87);
  l1->SetHeader("0.4<Pt_{a}<0.8(GeV/C)","C");
  TLegend *l2 = new TLegend(0.30,0.75,0.62,0.87);
  l2->SetHeader("0.8<Pt_{a}<1.2(GeV/C)","C");
  TLegend *l3 = new TLegend(0.30,0.75,0.62,0.87);
  l3->SetHeader("1.2<Pt_{a}<1.8(GeV/C)","C");
  TLegend *l4 = new TLegend(0.30,0.75,0.62,0.87);
  l4->SetHeader("1.8<Pt_{a}<2.6(GeV/C)","C");
  TLegend *l5 = new TLegend(0.30,0.75,0.62,0.87);
  l5->SetHeader("2.6<Pt_{a}<3.5(GeV/C)","C");
  TLegend *le[5] = {l1,l2,l3,l4,l5};
  for(int l=0; l<5; l++){
    le[l]->SetTextSize(0.05);
    le[l]->SetTextFont(62);
    le[l]->SetBorderSize(0);
    le[l]->SetFillStyle(0);
  } 

   TLegend*lev = new TLegend(0.10,0.1,0.35,0.3);
  lev->AddEntry((TObject*)0, "0-10%", "");
  //lev->AddEntry((TObject*)0, "Au+Au", "");
  lev->AddEntry((TObject*)0, "#sqrt{s_{NN}}= 19.6 GeV", "");
  lev->SetTextFont(62);
  lev->SetTextSize(0.09);
  lev->SetBorderSize(0);
  lev->SetFillStyle(0);
  lev->SetTextColor(4);


  TLegend*lev2 = new TLegend(0.25, 0.30, 0.65, 0.55);
  lev2->AddEntry((TObject*)0, "0-10%", "");
  lev2->AddEntry((TObject*)0, "Au+Au", "");
  lev2->AddEntry((TObject*)0, "#sqrt{s_{NN}} = 19.6GeV", "");
  lev2->SetTextFont(62);
  lev2->SetTextSize(0.05);
  lev2->SetBorderSize(2);
  lev2->SetFillStyle(0);
 






 
  TCanvas* c2 = new TCanvas("c2","v1even(pt)",800,600);

  
  TGraphErrors* gr_b = new TGraphErrors(Nb);
  for (int j = 0; j < Nb; j++) {
    gr_b->SetName("V1_Even"); 
    gr_b->SetPoint(j, ptbcenter[j], v1b_best[j]);
    gr_b->SetPointError(j, 0.0, v1b_errv[j]);
  }
  gr_b->GetYaxis()->SetRangeUser(-0.04, 0.3);
  gr_b->GetYaxis()->SetTitleSize(0.05);
  gr_b->GetYaxis()->SetTitleOffset(0.9);
  gr_b->SetMarkerStyle(30);
  gr_b->SetMarkerColor(kBlack);
  gr_b->SetMarkerSize(1.5);
  gr_b->SetLineColor(kBlack);
  gr_b->SetTitle("V1_{Even}");
  gr_b->Draw("AP");
  line->Draw("SAME");
  lev2->Draw("SAME");
  
  gr_b->GetXaxis()->SetTitle("p_{T}^{b} (GeV/c)");
  gr_b->GetYaxis()->SetTitle("v_{1}^{even}");
  c2->SaveAs("v1even_fit_19.eps");
  gr_b->Write();

  
  
  //fit
  
  TCanvas* c1 = new TCanvas("c1","Fit to v11",1350,700);
  c1->Divide(Na,2,0,0); 
  
  
  
  
  for (int i = 0; i < Na; i++) {
    c1->cd(i+1);
   // gPad->SetTickx(1);
    //gPad->SetTicky(1);
	
    gPad->SetBottomMargin(0.00);
        gPad->SetTopMargin(0.04);

        if (i == 0)
            gPad->SetLeftMargin(0.20);
        else
            gPad->SetLeftMargin(0.00);

        if (i == Na-1)
            gPad->SetRightMargin(0.04);
        else
            gPad->SetRightMargin(0.00);
		
		if(i==2){
			gPad->SetLeftMargin(0.0);
		}
    
    TGraphErrors* gr = new TGraphErrors(Nb);
    //gr->GetYaxis()->SetRangeUser(-0.001, 0.005);
    for (int j = 0; j < Nb; j++) {
      gr->SetName(Form("gr_v11_%d", i+1)); 
      gr->SetPoint(j, ptbcenter[j], v11[i][j]);
      gr->SetPointError(j, 0.0, errv[i][j]);
    }

    gr->GetXaxis()->SetTitleSize(0.05);
    gr->GetYaxis()->SetTitleSize(0.05);
    gr->SetMarkerStyle(24);
    gr->SetMarkerColor(kRed);
    gr->SetLineColor(kRed);
    gr->SetMarkerSize(2.0);
    
    // Titles only on outer axes
    gr->SetTitle("");
   
    
    // X title only on last pad
    if (i == 3) {
      gr->GetXaxis()->SetTitle("p_{T}^{b} (GeV/c)");
      gr->GetXaxis()->SetTitleSize(0.05);
    }

   
    
    // Y title only on first pad
    if (i == 0) {
      gr->GetYaxis()->SetTitle("v_{11}");
	  gr->GetYaxis()->CenterTitle("");
      gr->GetYaxis()->SetTitleSize(0.1);
	   gr->GetYaxis()->SetTitleOffset(0.78);
    } else {
      gr->GetYaxis()->SetTitle("");
    }

    gr->GetYaxis()->SetRangeUser(-0.1,0.009);
    gr->Draw("APE");
    line->Draw("SAME");
    if(i==1){
      lev->Draw("SAME");
      
    }

    if(i==0){
      l1->Draw("SAME");
    }
    if(i==1){
      l2->Draw("SAME");
    }
    if(i==2){
      l3->Draw("SAME");
    }
    if(i==3){
      l4->Draw("SAME");
    }
    if(i==4){
      l5->Draw("SAME");
    }

    
    TGraph* gr_fit = new TGraph(Nb);
    for (int j = 0; j < Nb; j++) {
      double model = ModelV11(v1a_best[i], v1b_best[j], ptacenter[i], ptbcenter[j], K_best);
      gr_fit->SetPoint(j, ptbcenter[j], model);
    }
    gr_fit->SetTitle(" ");
    gr_fit->SetLineColor(kBlue);
    gr_fit->SetLineWidth(3);
    gr_fit->Draw("L SAME");
    gr->Write();
	
	
	
	
    c1->cd(Na + i + 1);

    //gPad->SetTickx(1);
    //gPad->SetTicky(1);

    gPad->SetTopMargin(0.0);
    gPad->SetBottomMargin(0.20);

    if (i == 0)
        gPad->SetLeftMargin(0.20);
    else
        gPad->SetLeftMargin(0.00);

    if (i == Na-1)
        gPad->SetRightMargin(0.04);
    else
        gPad->SetRightMargin(0.00);
	
	if(i==2){
		gPad->SetRightMargin(0.0);
	}


    // ------------------------------------------------------------
    // Data / Fit graph
    // ------------------------------------------------------------

    TGraphErrors* gr_ratio = new TGraphErrors();

    int nratio = 0;

    for (int j = 0; j < Nb; j++) {

        double model =
            ModelV11(v1a_best[i],
                      v1b_best[j],
                      ptacenter[i],
                      ptbcenter[j],
                      K_best);

        // Avoid division by zero
        if (fabs(model) < 1e-10)
            continue;

        double ratio = v11[i][j] / model;

        double ratioErr = errv[i][j] / fabs(model);

        gr_ratio->SetPoint(nratio,
                           ptbcenter[j],
                           ratio);

        gr_ratio->SetPointError(nratio,
                                0.0,
                                ratioErr);

        nratio++;
    }


    gr_ratio->SetTitle("");

    gr_ratio->SetMarkerStyle(24);
    gr_ratio->SetMarkerColor(kBlue);
    gr_ratio->SetLineColor(kBlue);
    gr_ratio->SetMarkerSize(1.0);

    gr_ratio->GetYaxis()->SetRangeUser(0.5,1.5);
	gr_ratio->GetYaxis()->SetNdivisions(508);

    gr_ratio->GetYaxis()->SetTitle("Data / Fit");
  gr_ratio->GetYaxis()->CenterTitle("");
    gr_ratio->GetYaxis()->SetTitleSize(0.1);
   gr_ratio->GetYaxis()->SetTitleOffset(0.78);
   if(i==2)gr_ratio->GetXaxis()->SetTitle("p_{T}^{b} (GeV/c)");

    gr_ratio->GetYaxis()->SetTitleSize(0.08);
    gr_ratio->GetYaxis()->SetLabelSize(0.07);

    gr_ratio->GetXaxis()->SetTitleSize(0.08);
    gr_ratio->GetXaxis()->SetLabelSize(0.07);

    if (i != 0)
        gr_ratio->GetYaxis()->SetTitle("");

    gr_ratio->Draw("APE");


    // ------------------------------------------------------------
    // Ratio = 1 line
    // ------------------------------------------------------------

    TLine* ratioLine =
        new TLine(ptbcenter[0], 1.0,
                  ptbcenter[Nb-1], 1.0);

    ratioLine->SetLineColor(kBlack);
    ratioLine->SetLineStyle(2);
    ratioLine->SetLineWidth(2);

    ratioLine->Draw("SAME");

	gr_ratio->Write();

	
}
  
  c1->SaveAs("v11_chg_fit_19.pdf");
  
  
 
  
  // Print summary
  for (int i = 0; i < Na; i++) {
    cout << Form("v1a(pt=%.3f) = % .6e", ptacenter[i], v1a_best[i]) << endl;
  }
  
  cout<<"//***************************************//"<<endl;
  
  cout<<"The V1even We need to Plot"<<endl;
  
  cout<<"K"<<" =>  "<<K_best<<endl;
  
  cout<<"//******//"<<endl;
  for (int j = 0; j < Nb; j++) {
    cout << Form("v1b(pt=%.3f) = % .6e", ptbcenter[j], v1b_best[j]) << endl;
  }
  
  cout<<"//********************************************//"<<endl;
  
  
  
  
  

  fo->Close();
}

