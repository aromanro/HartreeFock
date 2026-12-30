#include "stdafx.h"
#include "HartreeFock.h"
#include "HartreeFockDoc.h"
#include "InfraredOptionsDialog.h"
#include "InfraredOptionsResource.h"
#include "BasisSets.h"
#include <atlconv.h>
#include <iomanip>
#include <sstream>

namespace {
    using namespace HartreeFock;
    class InfraredDialog final : public CDialog {
        const bool mp2;
        const PropertyTask task;
        bool ready=false;
        std::string baseFile, deltaFile;
        void browse(bool delta) {
            CFileDialog dialog(TRUE,L"field",nullptr,OFN_FILEMUSTEXIST | OFN_NOCHANGEDIR,
                               L"CO2 field (*.field)|*.field||",this);
            dialog.m_ofn.lpstrTitle=delta ? L"CCSD(T) - MP2 correction" : L"MP2 force and dipole field";
            if(dialog.DoModal()!=IDOK) return;
            const std::string file(CW2A(dialog.GetPathName(),CP_UTF8));
            if(delta) deltaFile=file;
            else if(file!=baseFile) {
                baseFile=file;
                deltaFile.clear();
            }
        }
        void add(int id,const wchar_t* text) {
            SendDlgItemMessage(id,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(text));
        }
        bool checked(int id) const { return IsDlgButtonChecked(id)==BST_CHECKED; }
        void set(int id,double v) {
            std::wostringstream out;
            out.imbue(std::locale::classic());
            out<<std::setprecision(12)<<v;
            SetDlgItemText(id,out.str().c_str());
        }
        template<class T=double> T number(int id) const {
            CString value;
            GetDlgItemText(id,value);
            std::wistringstream in(value.GetString());
            in.imbue(std::locale::classic());
            T x;
            if(!(in>>x) || !(in>>std::ws).eof())
                throw std::invalid_argument("Check the infrared settings. Use a period for the decimal point.");
            return x;
        }
        void update() {
            const bool cell=checked(IDC_IR_MEASURE), self=checked(IDC_IR_CAPTURE);
            for(int id:{IDC_IR_TEMPERATURE,IDC_IR_PRESSURE,IDC_IR_FRACTION,IDC_IR_PATH,
                        IDC_IR_SPACING,IDC_IR_INSTRUMENT,IDC_IR_RESOLUTION,IDC_IR_OUTPUT})
                GetDlgItem(id)->EnableWindow(cell);
            GetDlgItem(IDC_IR_CELL_PRESET)->EnableWindow(task!=PropertyTask::RadialIR);
            GetDlgItem(IDC_IR_CAPTURE)->EnableWindow(cell && task!=PropertyTask::RadialIR);
            GetDlgItem(IDC_IR_NATURAL)->EnableWindow(cell && task==PropertyTask::AnharmonicIR);
            GetDlgItem(IDC_IR_WIDTH)->EnableWindow(cell && !self);
            const bool rotational=cell && self && task==PropertyTask::AnharmonicIR;
            GetDlgItem(IDC_IR_STATE_WIDTHS)->EnableWindow(rotational);
            if(!self || task!=PropertyTask::AnharmonicIR) CheckDlgButton(IDC_IR_STATE_WIDTHS,BST_UNCHECKED);
            for(int id:{IDC_IR_LINE_MIXING,IDC_IR_NITROGEN}) {
                if(!checked(IDC_IR_STATE_WIDTHS)) CheckDlgButton(id,BST_UNCHECKED);
                GetDlgItem(id)->EnableWindow(rotational && checked(IDC_IR_STATE_WIDTHS));
            }
            if(cell && !self && GetDlgItem(IDC_IR_WIDTH)->GetWindowTextLength()==0)
                set(IDC_IR_WIDTH,options.hwhmCmPerAtm);
            if(cell && self) {
                try {
                    if(checked(IDC_IR_STATE_WIDTHS)) SetDlgItemText(IDC_IR_WIDTH,L"");
                    else set(IDC_IR_WIDTH,CO2SelfWidth(number(IDC_IR_TEMPERATURE)));
                }
                catch(const std::invalid_argument&) { SetDlgItemText(IDC_IR_WIDTH,L""); }
            }
            SetDlgItemText(IDC_IR_RES_LABEL,SendDlgItemMessage(IDC_IR_INSTRUMENT,CB_GETCURSEL)==1 ?
                L"First zero (cm^-1)" : L"FWHM (cm^-1)");
            GetDlgItem(IDC_IR_CO2_GRID)->EnableWindow(mp2);
            const bool grid=mp2 && checked(IDC_IR_CO2_GRID), archive=checked(IDC_IR_USE_ARCHIVE);
            GetDlgItem(IDC_IR_USE_ARCHIVE)->EnableWindow(grid);
            GetDlgItem(IDC_IR_CORRECTION)->EnableWindow(grid && !archive);
            for(int id:{IDC_IR_MP2_FILE,IDC_IR_DELTA_FILE,IDC_IR_MP2_PATH,IDC_IR_DELTA_PATH})
                GetDlgItem(id)->EnableWindow(grid && archive);
            GetDlgItem(IDC_IR_CLEAR_DELTA)->EnableWindow(grid && archive && !deltaFile.empty());
            SetDlgItemText(IDC_IR_MP2_PATH,CA2W(baseFile.empty()?"Choose the base field":baseFile.c_str(),CP_UTF8));
            SetDlgItemText(IDC_IR_DELTA_PATH,CA2W(deltaFile.empty()?"Optional":deltaFile.c_str(),CP_UTF8));
        }
        void showCell() {
            CheckDlgButton(IDC_IR_MEASURE,options.enabled);
            CheckDlgButton(IDC_IR_CAPTURE,options.co2SelfWidth);
            CheckDlgButton(IDC_IR_NATURAL,options.naturalCO2);
            CheckDlgButton(IDC_IR_STATE_WIDTHS,options.co2StateWidths);
            CheckDlgButton(IDC_IR_LINE_MIXING,options.co2LineMixing);
            CheckDlgButton(IDC_IR_NITROGEN,options.co2InNitrogen);
            set(IDC_IR_TEMPERATURE,options.temperatureK);
            set(IDC_IR_PRESSURE,options.pressureBar);
            set(IDC_IR_PATH,options.lengthMm);
            set(IDC_IR_FRACTION,options.moleFraction);
            set(IDC_IR_WIDTH,options.hwhmCmPerAtm);
            set(IDC_IR_SPACING,options.sampleStepCm);
            set(IDC_IR_RESOLUTION,options.resolutionCm);
            SendDlgItemMessage(IDC_IR_INSTRUMENT,CB_SETCURSEL,options.sincSquared);
            SendDlgItemMessage(IDC_IR_OUTPUT,CB_SETCURSEL,static_cast<int>(options.signal));
        }
        BOOL OnInitDialog() override {
            CDialog::OnInitDialog();
            add(IDC_IR_INSTRUMENT,L"Gaussian");
            add(IDC_IR_INSTRUMENT,L"Sinc squared");
            add(IDC_IR_OUTPUT,L"Absorbed fraction");
            add(IDC_IR_OUTPUT,L"Transmission");
            add(IDC_IR_OUTPUT,L"Absorbance");
            add(IDC_IR_CORRECTION,L"MP2 only");
            for(const auto& entry:BasisSets::catalog) add(IDC_IR_CORRECTION,entry.name);
            SendDlgItemMessage(IDC_IR_CORRECTION,CB_SETCURSEL,options.correctionBasis+1);
            CheckDlgButton(IDC_IR_CO2_GRID,mp2 && options.co2Grid);
            baseFile=options.fieldPath;
            deltaFile=options.correctionPath;
            CheckDlgButton(IDC_IR_USE_ARCHIVE,!baseFile.empty());
            showCell();
            ready=true;
            update();
            return TRUE;
        }
        BOOL OnCommand(WPARAM w,LPARAM l) override {
            const int id=LOWORD(w),action=HIWORD(w);
            if(ready && id==IDC_IR_CELL_PRESET && action==BN_CLICKED) {
                const auto old=options;
                options=CO2CellPreset();
                options.naturalCO2=task==PropertyTask::AnharmonicIR;
                options.co2Grid=old.co2Grid;
                options.correctionBasis=old.correctionBasis;
                showCell();
                update();
                return TRUE;
            }
            if(ready && action==BN_CLICKED && (id==IDC_IR_MP2_FILE || id==IDC_IR_DELTA_FILE ||
                id==IDC_IR_CLEAR_DELTA || id==IDC_IR_USE_ARCHIVE)) {
                if(id==IDC_IR_CLEAR_DELTA) deltaFile.clear();
                if(id==IDC_IR_MP2_FILE || id==IDC_IR_DELTA_FILE) browse(id==IDC_IR_DELTA_FILE);
                update();
                return TRUE;
            }
            if(ready && ((id==IDC_IR_TEMPERATURE && action==EN_CHANGE) ||
                         (id==IDC_IR_INSTRUMENT && action==CBN_SELCHANGE) ||
                         (action==BN_CLICKED && (id==IDC_IR_MEASURE || id==IDC_IR_CAPTURE || id==IDC_IR_STATE_WIDTHS || id==IDC_IR_CO2_GRID))))
                update();
            return CDialog::OnCommand(w,l);
        }
        void OnOK() override {
            try {
                auto p=options;
                p.enabled=checked(IDC_IR_MEASURE);
                if(p.enabled) {
                    p.co2SelfWidth=checked(IDC_IR_CAPTURE);
                    p.co2StateWidths=checked(IDC_IR_STATE_WIDTHS);
                    p.co2LineMixing=checked(IDC_IR_LINE_MIXING);
                    p.co2InNitrogen=checked(IDC_IR_NITROGEN);
                    p.naturalCO2=checked(IDC_IR_NATURAL);
                    p.temperatureK=number(IDC_IR_TEMPERATURE);
                    p.pressureBar=number(IDC_IR_PRESSURE);
                    p.moleFraction=number(IDC_IR_FRACTION);
                    p.lengthMm=number(IDC_IR_PATH);
                    p.hwhmCmPerAtm=p.co2SelfWidth ? CO2SelfWidth(p.temperatureK) : number(IDC_IR_WIDTH);
                    p.sampleStepCm=number(IDC_IR_SPACING);
                    p.resolutionCm=number(IDC_IR_RESOLUTION);
                    p.sincSquared=SendDlgItemMessage(IDC_IR_INSTRUMENT,CB_GETCURSEL)==1;
                    p.signal=static_cast<InfraredSignal>(SendDlgItemMessage(IDC_IR_OUTPUT,CB_GETCURSEL));
                }
                p.co2Grid=mp2 && checked(IDC_IR_CO2_GRID);
                p.fieldPath.clear();
                p.correctionPath.clear();
                if(p.co2Grid) {
                    if(checked(IDC_IR_USE_ARCHIVE)) {
                        if(baseFile.empty()) throw std::invalid_argument("Choose a saved MP2 field.");
                        p.fieldPath=baseFile;
                        p.correctionPath=deltaFile;
                    } else {
                        p.correctionBasis=int(SendDlgItemMessage(IDC_IR_CORRECTION,CB_GETCURSEL))-1;
                    }
                }
                ValidateInfraredOptions(p);
                options=p;
                CDialog::OnOK();
            } catch(const std::exception& e) { AfxMessageBox(CString(e.what()),MB_ICONWARNING); }
        }
    public:
        InfraredOptions options;
        InfraredDialog(CWnd* parent,const InfraredOptions& p,bool isMP2,PropertyTask t)
            : CDialog(IDD_IR_OPTIONS,parent),mp2(isMP2),task(t),options(p) {
            if(task!=PropertyTask::AnharmonicIR) options.naturalCO2=false;
            if(task==PropertyTask::RadialIR) options.co2SelfWidth=false;
        }
    };
}

bool EditInfraredOptions(CWnd* parent,HartreeFock::InfraredOptions& options,bool mp2Anharmonic,
                         HartreeFock::PropertyTask task) {
    InfraredDialog dialog(parent,options,mp2Anharmonic,task);
    if(dialog.DoModal()!=IDOK) return false;
    options=dialog.options;
    return true;
}

void ConfigureInfraredJob(HartreeFock::PropertyJob& job,const HartreeFock::InfraredOptions& options,
                          CHartreeFockDoc& document) {
    using namespace HartreeFock;
    if(job.task!=PropertyTask::Infrared && job.task!=PropertyTask::AnharmonicIR &&
       job.task!=PropertyTask::RadialIR) return;
    ValidateInfraredOptions(options);
    if(options.enabled) {
        const auto& molecule=job.surface.molecule;
        if(options.co2SelfWidth && !SupportsCO2Rotation(molecule))
            throw std::invalid_argument("Calculated CO2 widths require neutral, symmetric linear O-C-O. "
                                        "For another molecule, enter a manual width in IR options.");
        if(options.naturalCO2 && (job.task!=PropertyTask::AnharmonicIR ||
           !SupportsNaturalCO2(molecule,job.massesU)))
            throw std::invalid_argument("Natural CO2 requires anharmonic IR of 16O-12C-16O. "
                                        "Clear Masses to use the reference isotopes.");
        if(options.co2StateWidths && (job.task!=PropertyTask::AnharmonicIR ||
           !SupportsCO2Rotation(molecule,job.massesU)))
            throw std::invalid_argument("J-dependent widths require anharmonic IR of symmetric O-C-O with VCI rotation.");
    }
    if(!options.co2Grid) return;
    if(job.task!=PropertyTask::AnharmonicIR || job.surface.method!=PostHFMethod::MP2)
        throw std::invalid_argument("Choose MP2 and anharmonic IR or disable the symmetric CO2 grid.");
    auto& grid=job.co2Grid.emplace();
    job.surface.dipoleMethod=DipoleMethod::RelaxedMP2;
    if(!options.fieldPath.empty()) {
        grid.fieldPath=options.fieldPath;
        grid.correctionPath=options.correctionPath;
        return;
    }
    if(options.correctionBasis>=0) {
        const int index=options.correctionBasis;
        if(index>=int(std::size(BasisSets::catalog))) throw std::invalid_argument("Choose a correction basis.");
        const auto* basis=document.GetBasis(index);
        if(!basis || !basis->Supports(6,8))
            throw std::invalid_argument("Choose a CCSD(T) - MP2 basis supporting carbon and oxygen.");
        grid.correction.emplace().atoms={*basis->FindAtomByZ(6),*basis->FindAtomByZ(8)};
        grid.correctionName=BasisSets::catalog[index].file;
    }
}
