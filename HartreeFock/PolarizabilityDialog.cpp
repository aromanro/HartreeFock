#include "stdafx.h"
#include "HartreeFock.h"
#include "HartreeFockDoc.h"
#include "PolarizabilityDialog.h"
#include "CalculationProgress.h"
#include "DirectTDHF.h"
#include "HartreeFockAlgorithm.h"
#include <cerrno>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <future>

namespace {
    using namespace Spectral;
    enum Source { Direct, FullSum, SavedSum };
    constexpr const wchar_t* axes[] = {L"Photon energy (eV)", L"Wavelength (nm)", L"Wavenumber (cm^-1)",
        L"Frequency (THz)", L"Energy (hartree)"};
    constexpr const wchar_t* units[] = {L"eV",L"nm",L"cm^-1",L"THz",L"hartree"};
    constexpr const wchar_t* components[] = {L"Isotropic",L"xx",L"yy",L"zz",L"xy",L"xz",L"yz"};
    constexpr const wchar_t* methods[] = {L"CIS",L"TDHF",L"CIS(D)",L"EOM-CCSD",L"EOM-CCSD(T)(a)*",
        L"Delta-SCF",L"NOCI",L"FCI",L"CASCI",L"CASSCF"};

    CString savedMethod(const SpectrumRun& run)
    {
        CString method = methods[static_cast<int>(run.method)];
        if (run.method==SpectrumMethod::CASCI || run.method==SpectrumMethod::CASSCF) {
            method.AppendFormat(L"(%d,%d)",run.ciSummary.size.activeElectrons,run.ciSummary.size.activeOrbitals);
            if (HartreeFock::CorrectCAS(CIMethod(run.method),run.ci))
                method.AppendFormat(L" + %s (CAS dipoles)",HartreeFock::CIText::correctionName(run.ci.correction));
        }
        return method;
    }

    CString decimal(double value)
    {
        CString text;
        text.Format(L"%.15g",value);
        if (std::wcstod(text,nullptr)!=value) text.Format(L"%.17g",value);
        return text;
    }

    CString subject(CHartreeFockDoc& document, const Options& o, SpectrumTarget target)
    {
        if (target == SpectrumTarget::HydrogenET) return L"H (even-tempered)";
        CString name;
        if (target == SpectrumTarget::Molecule) {
            name = o.m_atom1 + L"-" + o.m_atom2;
            if (o.twoAtom1) {
                name += L"-" + o.m_atom1;
                name.AppendFormat(L"  %.5g deg",o.bondAngle);
            }
        } else name = target == SpectrumTarget::Atom2 ? o.m_atom2 : o.m_atom1;
        name += L"  /  ";
        name += BasisSets::catalog[o.basis].name;
        if (const auto* selected = document.GetBasis(o))
            name += o.Spherical(selected->spherical) ? L" (spherical)" : L" (Cartesian)";
        if (o.diffuseLayers) name.AppendFormat(L" + %d diffuse",o.diffuseLayers);
        return name;
    }

    double ordinate(const DipoleResponse& p, int quantity, int component)
    {
        if (quantity == 2) return p.crossSectionMb();
        constexpr int row[] = {0,0,1,2,0,0,1}, col[] = {0,0,1,2,1,2,2};
        const auto value = component ? p.alpha(row[component],col[component]) : p.isotropic();
        return quantity ? value.imag() : value.real();
    }
}

struct PolarizabilitySession {
    DipoleScan scan;
    Source source = Direct;
    SpectrumTarget target = SpectrumTarget::Molecule;
    double bond = 0.;
    CString description;
    bool unrestricted = false;
    std::size_t negative = 0;
    int quantity = 0, component = 0, index = 0, jobs = 0;
};

namespace {
    class PolarizabilityDialog final : public CDialog {
    public:
        PolarizabilityDialog(CHartreeFockDoc& doc, const Options& o)
            : CDialog(IDD_POLARIZABILITY), document(doc), options(o), saved(doc.polarizabilitySession) {}
    private:
        CHartreeFockDoc& document;
        const Options& options;
        std::shared_ptr<PolarizabilitySession>& saved;
        Chart chart;
        CFont reportFont;
        bool showingSavedTarget = false;
        int freshTarget = 0;
        CString freshBond;
        bool plotted = false;
        std::shared_ptr<HartreeFockThread> setup;
        std::shared_ptr<CalculationUI::Progress> progress;
        std::future<std::shared_ptr<PolarizabilitySession>> worker;

        void add(int id, const wchar_t* label) { SendDlgItemMessage(id,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(label)); }
        void select(int id, int value) { SendDlgItemMessage(id,CB_SETCURSEL,value); }
        int selected(int id) { return static_cast<int>(SendDlgItemMessage(id,CB_GETCURSEL)); }
        void number(int id, double value)
        {
            SetDlgItemText(id,decimal(value));
        }
        double input(int id, const char* message)
        {
            CString text;
            GetDlgItemText(id,text);
            text.Trim();
            wchar_t* end = nullptr;
            errno = 0;
            const double value = std::wcstod(text,&end);
            if (text.IsEmpty() || *end || errno == ERANGE || !std::isfinite(value))
                throw std::invalid_argument(message);
            return value;
        }
        void setGrid(const DipoleGrid& grid)
        {
            select(IDC_DP_UNIT,static_cast<int>(grid.unit));
            number(IDC_DP_MIN,grid.first);
            number(IDC_DP_MAX,grid.last);
            SetDlgItemInt(IDC_DP_COUNT,grid.count);
            number(IDC_DP_DAMPING,grid.dampingEV);
        }

        bool hasTransitions() const
        {
            return document.spectrumRun && !document.spectrumRun->spectrum.transitions.empty();
        }

        // The current Options and an older absorption run may describe
        // different atoms. Keep the editable inputs separate from the
        // read-only geometry actually used by a saved state sum.
        void showTarget(bool initialize = false)
        {
            const bool reuse = selected(IDC_DP_SOURCE)==SavedSum && hasTransitions();
            if (!initialize && reuse==showingSavedTarget) return;
            if (!initialize && reuse) {
                freshTarget = selected(IDC_DP_TARGET);
                GetDlgItemText(IDC_DP_BOND,freshBond);
            }
            showingSavedTarget = reuse;
            const auto& o = reuse ? document.options : options;
            SendDlgItemMessage(IDC_DP_TARGET,CB_RESETCONTENT);
            add(IDC_DP_TARGET,L"Molecule");
            add(IDC_DP_TARGET,L"First atom - " + o.m_atom1);
            add(IDC_DP_TARGET,L"Second atom - " + o.m_atom2);
            add(IDC_DP_TARGET,L"H (even-tempered)");
            if (reuse) {
                const auto& run = *document.spectrumRun;
                select(IDC_DP_TARGET,static_cast<int>(run.target));
                if (run.target==SpectrumTarget::Molecule) number(IDC_DP_BOND,run.bondAngstrom);
                else SetDlgItemText(IDC_DP_BOND,L"");
            } else {
                select(IDC_DP_TARGET,freshTarget);
                SetDlgItemText(IDC_DP_BOND,freshBond);
            }
        }
        BOOL OnInitDialog() override
        {
            CDialog::OnInitDialog();
            if (reportFont.CreatePointFont(86,L"Consolas"))
                GetDlgItem(IDC_DP_REPORT)->SetFont(&reportFont);
            add(IDC_DP_SOURCE,L"Direct TDHF / UTDHF");
            add(IDC_DP_SOURCE,L"TDHF / UTDHF - all states");
            if (hasTransitions()) add(IDC_DP_SOURCE,L"Last absorption spectrum - state sum");
            for (auto axis : axes) add(IDC_DP_UNIT,axis);
            for (auto label : {L"Real polarizability",L"Imag. polarizability",L"Cross section (Mb)"})
                add(IDC_DP_QUANTITY,label);
            for (auto label : components) add(IDC_DP_COMPONENT,label);
            const bool fresh = saved && saved->source!=SavedSum;
            select(IDC_DP_SOURCE,saved && (fresh || hasTransitions()) ? saved->source : Direct);
            freshTarget = static_cast<int>(fresh ? saved->target : options.spectrumTarget);
            freshBond = decimal(fresh && saved->bond>0. ? saved->bond :
                (options.spectrumBondAngstrom > 0. ? options.spectrumBondAngstrom : options.XMinBondLength));
            showTarget(true);
            select(IDC_DP_QUANTITY,saved ? saved->quantity : 0);
            select(IDC_DP_COMPONENT,saved ? saved->component : 0);
            CalculationUI::fillJobs(*this, IDC_DP_JOBS);
            if (saved) select(IDC_DP_JOBS,saved->jobs);
            setGrid(saved ? saved->scan.grid : DipoleGrid{});
            if (saved) {
                present();
                SetDlgItemText(IDC_DP_STATUS,L"Showing the last completed calculation.");
            } else SetDlgItemText(IDC_DP_STATUS,L"Every scan also computes the undamped static polarizability.");
            enable();
            return TRUE;
        }

        void enable()
        {
            const bool ready = !worker.valid();
            const bool reuse = showingSavedTarget;
            const auto target = static_cast<SpectrumTarget>(selected(IDC_DP_TARGET));
            for (int id : {IDC_DP_SOURCE,IDC_DP_UNIT,IDC_DP_MIN,IDC_DP_MAX,IDC_DP_COUNT,
                    IDC_DP_DAMPING,IDC_DP_STATIC,IDC_DP_QUANTITY,IDC_DP_JOBS,IDOK}) GetDlgItem(id)->EnableWindow(ready);
            GetDlgItem(IDC_DP_TARGET)->EnableWindow(ready && !reuse);
            GetDlgItem(IDC_DP_BOND)->EnableWindow(ready && !reuse && target==SpectrumTarget::Molecule);
            GetDlgItem(IDC_DP_COMPONENT)->EnableWindow(ready && selected(IDC_DP_QUANTITY)!=2);
            GetDlgItem(IDC_DP_EXPORT)->EnableWindow(ready && saved);
            GetDlgItem(IDC_DP_GO)->EnableWindow(ready && saved && saved->scan.grid.count>1);
            GetDlgItem(IDC_DP_SAMPLE)->EnableWindow(ready && saved && saved->scan.grid.count>1);
            GetDlgItem(IDC_DP_PREVIOUS)->EnableWindow(ready && saved && saved->index>0);
            GetDlgItem(IDC_DP_NEXT)->EnableWindow(ready && saved && saved->index+1<saved->scan.grid.count);
            for (int id : {IDC_DP_EXPORT, IDOK}) GetDlgItem(id)->ShowWindow(ready ? SW_SHOW : SW_HIDE);
            CalculationUI::showProgress(*this, IDC_DP_PROGRESS, IDC_DP_PROGRESS_DETAILS, !ready);
            if (!saved) GetDlgItem(IDC_DP_PLOT)->Invalidate(FALSE);
            CString hint;
            if (reuse) {
                const auto& run = *document.spectrumRun;
                hint.Format(L"%s  /  %s\r\nUses only the %zu saved transitions.",subject(document,document.options,run.target).GetString(),
                    savedMethod(run).GetString(),run.spectrum.transitions.size());
            } else {
                hint = subject(document,options,target);
                hint += selected(IDC_DP_SOURCE)==Direct ? L"\r\nSolve at each frequency without computing excited states."
                    : L"\r\nSum over all TDHF excitations. No state or energy cutoff.";
            }
            SetDlgItemText(IDC_DP_HINT,hint);
        }

        void start()
        {
            if (worker.valid()) return;
            DipoleGrid grid;
            grid.unit = static_cast<SpectrumUnit>(selected(IDC_DP_UNIT));
            grid.first = input(IDC_DP_MIN,"Enter a finite lower limit.");
            grid.last = input(IDC_DP_MAX,"Enter a finite upper limit.");
            const double count = input(IDC_DP_COUNT,"Enter an integer number of points.");
            if (count < 1. || count > 100001. || count != std::floor(count))
                throw std::invalid_argument("Enter 1 to 100001 scan points.");
            grid.count = static_cast<int>(count);
            grid.dampingEV = input(IDC_DP_DAMPING,"Enter a finite damping in eV.");
            grid.validate();
            auto next = std::make_shared<PolarizabilitySession>();
            next->source = static_cast<Source>(selected(IDC_DP_SOURCE));
            next->target = static_cast<SpectrumTarget>(selected(IDC_DP_TARGET));
            next->quantity = selected(IDC_DP_QUANTITY);
            next->component = selected(IDC_DP_COMPONENT);
            std::shared_ptr<ElectronicSpectrum> lines;
            if (next->source == SavedSum) {
                if (!hasTransitions())
                    throw std::invalid_argument("Calculate an absorption spectrum with at least one transition first.");
                const auto& run = *document.spectrumRun;
                lines = std::make_shared<ElectronicSpectrum>(run.spectrum);
                next->target = run.target;
                next->bond = run.bondAngstrom;
                next->description = subject(document,document.options,run.target);
                if (run.diffuseH) next->description += L" +3 diffuse p";
                if (run.reducedMassH) next->description += L" (reduced mass)";
                next->description.AppendFormat(L"   /   Saved %s sum, %zu states",savedMethod(run).GetString(),
                    lines->transitions.size());
                if (run.limits.maxStates || run.limits.cutoffEV || run.method==SpectrumMethod::DeltaSCF ||
                    run.method==SpectrumMethod::NOCI || run.ciSummary.limitedWindow)
                    next->description += L" (limited state set)";
            } else {
                if (next->target == SpectrumTarget::Molecule) {
                    next->bond = input(IDC_DP_BOND,"Enter a finite bond length.");
                    if (next->bond <= 0.) throw std::invalid_argument("Bond length must be positive.");
                }
                next->description = subject(document,options,next->target);
                next->description += next->source == Direct ? L"   /   Direct TDHF" : L"   /   Full TDHF sum";
                setup = std::make_shared<HartreeFockThread>(options.ForSpectrum(next->target),&document);
            }
            if (next->target == SpectrumTarget::Molecule)
                next->description.AppendFormat(L"   /   R = %s A",decimal(next->bond).GetString());

            next->jobs = selected(IDC_DP_JOBS);
            progress = std::make_shared<CalculationUI::Progress>(L"Preparing the dipole response...");
            if (!SetTimer(1,100,nullptr)) throw std::runtime_error("Cannot monitor the calculation.");
            try {
                worker = std::async(std::launch::async,[next,grid,lines,reference=setup,p=progress] {
                    auto* cancel = &p->stop;
                    const auto update = [p](const std::string& stage, size_t done, size_t count) {
                        p->report(stage, done, count);
                    };
                    if (lines) {
                        next->unrestricted = lines->reference.type == SpectrumReference::Type::UHF;
                        const DipoleSum sum(*lines);
                        next->negative = sum.negativeCount();
                        next->scan = DipoleScan::calculate(grid,sum,cancel,next->jobs,update);
                    } else {
                        SpectrumRun request;
                        request.target = next->target;
                        request.bondAngstrom = next->bond;
                        p->report("Solving the Hartree-Fock reference");
                        auto hf = reference->PrepareSpectrumReference(request);
                        if (!hf || *cancel) throw std::runtime_error("Polarizability calculation canceled.");
                        next->unrestricted = ElectronicSpectrum::captureReference(*hf).type == SpectrumReference::Type::UHF;
                        if (next->source == Direct) {
                            p->report("Preparing the direct TDHF response");
                            const DirectTDHF solver(*hf);
                            next->scan = DipoleScan::calculate(grid,solver,cancel,next->jobs,update,solver.frequencyWorkspaceBytes());
                        } else {
                            p->report("Computing TDHF excited states");
                            const auto spectrum = HartreeFock::PostHFSpectrum(*hf,HartreeFock::PostHFMethod::TDHF,{});
                            next->scan = DipoleScan::calculate(grid,DipoleSum(spectrum),cancel,next->jobs,update);
                        }
                    }
                    return next;
                });
            } catch (...) {
                KillTimer(1);
                setup.reset();
                throw;
            }
            enable();
            drawProgress();
        }

        void drawProgress()
        {
            progress->draw(*this, IDC_DP_PROGRESS, IDC_DP_STATUS, IDC_DP_PROGRESS_DETAILS, saved != nullptr);
        }

        void poll()
        {
            if (!worker.valid()) return;
            if (worker.wait_for(std::chrono::seconds(0))!=std::future_status::ready) {
                drawProgress();
                return;
            }
            KillTimer(1);
            try {
                auto result = worker.get();
                if (!progress->stop) {
                    result->description += result->unrestricted ? L"   /   UHF" : L"   /   RHF";
                    saved = std::move(result);
                    present();
                    CString status;
                    status.Format(L"Finished   |   Static isotropic polarizability %.9g a.u.",
                        saved->scan.staticResponse.isotropic().real());
                    if (saved->negative) status.AppendFormat(L"   |   Omitted %zu negative EOM strengths.",saved->negative);
                    else if (!saved->scan.grid.dampingEV && saved->scan.grid.last>0.)
                        status += L"   |   Use positive damping for absorption.";
                    SetDlgItemText(IDC_DP_STATUS,status);
                }
            } catch (const std::exception& e) {
                if (!progress->stop) {
                    SetDlgItemText(IDC_DP_STATUS,L"Calculation failed. Previous results preserved.");
                    AfxMessageBox(CString(e.what()),MB_ICONWARNING);
                }
            }
            if (progress->stop) SetDlgItemText(IDC_DP_STATUS,L"Cancelled. Previous results preserved.");
            setup.reset();
            enable();
        }

        void report()
        {
            const auto& scan = saved->scan;
            const auto& p = scan.samples[saved->index];
            CString text;
            SetDlgItemInt(IDC_DP_SAMPLE,saved->index+1);
            text = saved->description + L"\r\n";
            if (saved->negative) text.AppendFormat(L"Warning - omitted %zu negative EOM strengths.\r\n",saved->negative);
            text.AppendFormat(L"Sample %d of %d  /  %s %s",saved->index+1,scan.grid.count,
                decimal(scan.grid.axis(saved->index)).GetString(),units[static_cast<int>(scan.grid.unit)]);
            if (scan.grid.unit!=SpectrumUnit::ElectronVolt) text.AppendFormat(L" (%.9g eV)",p.energyHartree*Hartree);
            text.AppendFormat(L"  /  Damping %.7g eV  /  Static mean %.9g a.u.\r\n",
                scan.grid.dampingEV,scan.staticResponse.isotropic().real());
            text.AppendFormat(L"Isotropic %.9g %+.9g i a.u.   /   Cross section %.9g Mb\r\n\r\n",
                p.isotropic().real(),p.isotropic().imag(),p.crossSectionMb());
            text += L"a.u.   ";
            for (int j=1; j<=6; ++j) text.AppendFormat(L"%12s",components[j]);
            for (int i=0; i<3; ++i) {
                text += i==0 ? L"\r\nStatic " : i==1 ? L"\r\nReal   " : L"\r\nImag.  ";
                for (int j=1; j<=6; ++j)
                    text.AppendFormat(L"%12.5g",ordinate(i==0 ? scan.staticResponse : p,i==2,j));
            }
            SetDlgItemText(IDC_DP_REPORT,text);
        }

        void plot()
        {
            const auto& scan = saved->scan;
            auto& g = scan.grid;
            chart.clear();
            chart.antialias = true;
            chart.useSpline = false;
            chart.XAxisLabel = axes[static_cast<int>(g.unit)];
            chart.YAxisLabel = saved->quantity==2 ? L"Cross section (Mb)" : L"Polarizability (a.u.)";
            if (saved->quantity==2) chart.title = L"Isotropic photoabsorption cross section";
            else chart.title.Format(L"%s polarizability   /   %s",saved->quantity ? L"Imaginary" : L"Real",
                components[saved->component]);
            std::vector<std::pair<double,double>> points;
            points.reserve(g.count);
            // Chart stores coordinates as floats. Shift and scale in double
            // precision first, even for scans only a few ulps wide.
            const double span=g.last-g.first;
            const bool relative=g.count>1 && span<1.e-5*g.first;
            if (relative) chart.XAxisLabel.AppendFormat(L" relative to %s",decimal(g.first).GetString());
            double lo=0., hi=0.;
            for (int i=0; i<g.count; ++i) {
                const double y=ordinate(scan.samples[i],saved->quantity,saved->component);
                lo=(std::min)(lo,y);
                hi=(std::max)(hi,y);
                points.emplace_back(g.count==1 ? .5 : (g.axis(i)-g.first)/span,y);
            }
            const double pad = g.count==1 ? (std::max)(.01,.05*g.first) : 0.;
            chart.XAxisMin=0.;
            chart.XAxisMax=1.;
            const double extra = hi==lo ? 1. : .06*(hi-lo);
            chart.YAxisMin=lo-extra;
            chart.YAxisMax=hi+extra;
            const double height=chart.YAxisMax-chart.YAxisMin;
            plotted=height>=FLT_MIN && height<=FLT_MAX;
            if (plotted) {
                chart.SetNumBigTicksX(4);
                chart.SetNumBigTicksY(4);
                chart.SetNumTicksX(20);
                chart.SetNumTicksY(20);
                std::list<CString> x,y;
                for (int i=0; i<=4; ++i) {
                    CString label;
                    label.Format(L"%.7g",(relative ? 0. : g.first)-pad+(span+2.*pad)*(i/4.));
                    x.push_back(label);
                    label.Format(L"%.4g",chart.YAxisMin+(chart.YAxisMax-chart.YAxisMin)*i/4);
                    y.push_back(label);
                }
                chart.SetXLabels(x);
                chart.SetYLabels(y);
                chart.AddDataSet(&points,2.f,RGB(20,84,146));
            }
            GetDlgItem(IDC_DP_PLOT)->Invalidate(FALSE);
        }

        void present()
        {
            report();
            plot();
        }

        void exportCSV()
        {
            CFileDialog file(FALSE,L"csv",L"dipole-response.csv",OFN_OVERWRITEPROMPT | OFN_NOCHANGEDIR,
                L"Dipole response (*.csv)|*.csv||",this);
            file.GetOFN().lpstrTitle=L"Export dipole response";
            if (file.DoModal()!=IDOK) return;
            std::ofstream out(std::filesystem::path(file.GetPathName().GetString()));
            CString calculation = saved->description;
            if (saved->negative) calculation.AppendFormat(L"   /   Omitted %zu negative EOM strengths",saved->negative);
            saved->scan.writeCSV(out,CStringA(calculation).GetString());
            out.close();
            if (!out) throw std::runtime_error("Failed to save the dipole response.");
        }

        void OnOK() override
        {
            try { start(); }
            catch (const std::exception& e) { AfxMessageBox(CString(e.what()),MB_ICONWARNING); }
        }

        void OnCancel() override
        {
            if (!worker.valid()) return CDialog::OnCancel();
            progress->stop=true;
            GetDlgItem(IDCANCEL)->EnableWindow(FALSE);
            if (setup) setup->Terminate();
            drawProgress();
        }

        BOOL OnCommand(WPARAM w, LPARAM l) override
        {
            const int id=LOWORD(w);
            if (HIWORD(w)==CBN_SELCHANGE) {
                if (id==IDC_DP_SOURCE) showTarget();
                if (saved && (id==IDC_DP_QUANTITY || id==IDC_DP_COMPONENT)) {
                    saved->quantity=selected(IDC_DP_QUANTITY);
                    saved->component=selected(IDC_DP_COMPONENT);
                    plot();
                }
                enable();
            }
            if (HIWORD(w)==BN_CLICKED && !worker.valid()) {
                if (id==IDC_DP_STATIC) {
                    setGrid({SpectrumUnit::ElectronVolt,0.,0.,1,0.});
                    return TRUE;
                }
                if (saved && id==IDC_DP_EXPORT) {
                    try { exportCSV(); }
                    catch (const std::exception& e) { AfxMessageBox(CString(e.what()),MB_ICONWARNING); }
                    return TRUE;
                }
                if (saved && (id==IDC_DP_PREVIOUS || id==IDC_DP_NEXT || id==IDC_DP_GO)) {
                    int index=saved->index+(id==IDC_DP_NEXT ? 1 : -1);
                    if (id==IDC_DP_GO) {
                        const auto value=GetDlgItemInt(IDC_DP_SAMPLE,nullptr,FALSE);
                        if (!value || value>static_cast<UINT>(saved->scan.grid.count)) {
                            AfxMessageBox(L"Enter a sample number within the completed scan.",MB_ICONWARNING);
                            SetDlgItemInt(IDC_DP_SAMPLE,saved->index+1);
                            return TRUE;
                        }
                        index=static_cast<int>(value)-1;
                    }
                    if (index>=0 && index<saved->scan.grid.count) {
                        saved->index=index;
                        report();
                        enable();
                    }
                    return TRUE;
                }
            }
            return CDialog::OnCommand(w,l);
        }

        LRESULT WindowProc(UINT message, WPARAM w, LPARAM l) override
        {
            if (message==WM_TIMER && w==1) {
                poll();
                return 0;
            }
            if (message==WM_DRAWITEM && w==IDC_DP_PLOT) {
                const auto item=reinterpret_cast<DRAWITEMSTRUCT*>(l);
                auto dc=CDC::FromHandle(item->hDC);
                CRect rect(item->rcItem);
                if (plotted) chart.Draw(dc,rect);
                else {
                    dc->FillSolidRect(rect,RGB(255,255,255));
                    dc->DrawText(saved ? L"Outside chart precision. See the report or CSV." :
                        worker.valid() ? L"Calculation in progress..." :
                        L"Calculate a dipole response to see the plot",rect,DT_CENTER | DT_VCENTER | DT_SINGLELINE);
                }
                return TRUE;
            }
            return CDialog::WindowProc(message,w,l);
        }
    };
}

void ShowPolarizabilityDialog(CHartreeFockDoc& document, const Options& options)
{
    PolarizabilityDialog dialog(document,options);
    if (dialog.DoModal()==-1) AfxMessageBox(L"Unable to open the polarizability dialog.",MB_ICONERROR);
}
