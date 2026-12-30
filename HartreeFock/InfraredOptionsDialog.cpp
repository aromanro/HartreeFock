#include "stdafx.h"
#include "HartreeFock.h"
#include "HartreeFockDoc.h"
#include "InfraredOptionsDialog.h"
#include "InfraredOptionsResource.h"
#include "BasisSets.h"
#include "WaterRotation.h"
#include <atlconv.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace {
    using namespace HartreeFock;
    // Imported grids carry the *actual* basis in their headers. The
    // disabled optical combo can contain an unrelated previous selection.
    int archiveCorrectionIndex(const std::string& path) {
        std::ifstream in(std::filesystem::u8path(path));
        std::string type,angular,kind,step,label;
        if(!(in>>type)) return -1;
        if(type=="H2O-2") {
            if(!(in>>angular>>kind>>step) || angular!="spherical" || kind!="delta") return -1;
        } else if(type!="CO2-delta-mu-v1" && type!="CO2-delta-v1") return -1;
        if(!(in>>std::quoted(label))) return -1;
        for(const std::string prefix:{"spherical ","Cartesian "})
            if(label.rfind(prefix,0)==0) label.erase(0,prefix.size());
        for(int i=0;BasisSets::valid(i);++i)
            if(label==BasisSets::catalog[i].file) return i;
        return -1;
    }

    class InfraredDialog final : public CDialog {
        const bool mp2,water;
        const PropertyTask task;
        bool ready=false;
        CString cellHint;
        std::string baseFile, deltaFile;
        int explicitBasis=BasisSets::augVDZIndex;
        void updateMoments(bool enabled,bool grid,bool archive) {
            const auto method=SendDlgItemMessage(IDC_IR_MOMENT_METHOD,CB_GETCURSEL);
            const bool corrected=grid && (archive ? !deltaFile.empty() :
                SendDlgItemMessage(IDC_IR_CORRECTION,CB_GETCURSEL)>0);
            int index=-1;
            if(method==3) index=explicitBasis;
            if(method==0 && corrected)
                index=archive ? archiveCorrectionIndex(deltaFile) :
                    int(SendDlgItemMessage(IDC_IR_CORRECTION,CB_GETCURSEL))-1;
            GetDlgItem(IDC_IR_MOMENT_METHOD)->EnableWindow(enabled);
            GetDlgItem(IDC_IR_MOMENT_BASIS)->EnableWindow(enabled && method==3);
            SendDlgItemMessage(IDC_IR_MOMENT_BASIS,CB_SETCURSEL,index);
            CString hint;
            if(!enabled) hint=L"Use the main basis for both gases. Auto uses MP2 and includes the optical CC correction when present.";
            else if(method==0 && corrected && !BasisSets::valid(index))
                hint=L"Unknown saved CC basis. Choose an explicit moments method and basis.";
            else {
                if(method==0) hint=L"Auto uses ";
                hint+=method==1 ? L"RHF" : index<0 ? L"MP2" : L"MP2 + CC correction";
                hint+=L". Both gases use the main basis and TDHF response.";
            }
            SetDlgItemText(IDC_IR_MOLECULAR_HINT,hint);
        }
        void browse(bool delta) {
            CFileDialog dialog(TRUE,L"field",nullptr,OFN_FILEMUSTEXIST | OFN_NOCHANGEDIR,
                               L"Force and dipole field (*.field)|*.field||",this);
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
            const bool cell=checked(IDC_IR_MEASURE);
            const bool grid=mp2 && checked(IDC_IR_CO2_GRID), archive=checked(IDC_IR_USE_ARCHIVE);
            const bool molecular=checked(IDC_IR_MOLECULAR);
            updateMoments(cell && molecular,grid,archive);
            SetDlgItemText(IDC_IR_CELL_HINT,molecular ?
                L"Use neutral closed shells and a basis with dipole-active virtual orbitals. "
                L"Changing moments requires Calculate. Replot can change cell conditions, spin weights, state widths and mixing." :
                cellHint.GetString());
            if(molecular) {
                CheckDlgButton(IDC_IR_CAPTURE,BST_UNCHECKED);
                if(!grid) CheckDlgButton(IDC_IR_NATURAL,BST_UNCHECKED);
                SetDlgItemText(IDC_IR_WIDTH,L"");
            } else CheckDlgButton(IDC_IR_MOLECULAR_STATE,BST_UNCHECKED);
            const bool states=checked(IDC_IR_MOLECULAR_STATE);
            if(!states) CheckDlgButton(IDC_IR_MOLECULAR_MIXING,BST_UNCHECKED);
            GetDlgItem(IDC_IR_MOLECULAR)->EnableWindow(cell);
            GetDlgItem(IDC_IR_MOLECULAR_STATE)->EnableWindow(cell && molecular);
            GetDlgItem(IDC_IR_MOLECULAR_MIXING)->EnableWindow(cell && states);
            GetDlgItem(IDC_IR_PARTNER_XYZ)->EnableWindow(cell && molecular);
            for(int id:{IDC_IR_PARTNER_EVEN,IDC_IR_PARTNER_ODD})
                GetDlgItem(id)->EnableWindow(cell && states);
            const bool self=checked(IDC_IR_CAPTURE);
            for(int id:{IDC_IR_TEMPERATURE,IDC_IR_PRESSURE,IDC_IR_FRACTION,IDC_IR_PATH,
                        IDC_IR_SPACING,IDC_IR_INSTRUMENT,IDC_IR_RESOLUTION,IDC_IR_OUTPUT})
                GetDlgItem(id)->EnableWindow(cell);
            GetDlgItem(IDC_IR_CELL_PRESET)->EnableWindow(task!=PropertyTask::RadialIR);
            GetDlgItem(IDC_IR_CAPTURE)->EnableWindow(cell && !molecular && task!=PropertyTask::RadialIR);
            GetDlgItem(IDC_IR_NATURAL)->EnableWindow(!water && cell && (!molecular || grid) && task==PropertyTask::AnharmonicIR);
            GetDlgItem(IDC_IR_WIDTH)->EnableWindow(cell && !self && !molecular);
            // Water uses the selected grid's equilibrium dipole for state widths.
            const bool rotational=self && task==PropertyTask::AnharmonicIR && (!water || grid);
            GetDlgItem(IDC_IR_STATE_WIDTHS)->EnableWindow(cell && rotational);
            if(!rotational) CheckDlgButton(IDC_IR_STATE_WIDTHS,BST_UNCHECKED);
            for(int id:{IDC_IR_LINE_MIXING,IDC_IR_NITROGEN}) {
                const bool available=checked(IDC_IR_STATE_WIDTHS) && (!water || id!=IDC_IR_NITROGEN);
                if(!available) CheckDlgButton(id,BST_UNCHECKED);
                GetDlgItem(id)->EnableWindow(cell && available);
            }
            if(cell && !self && !molecular && GetDlgItem(IDC_IR_WIDTH)->GetWindowTextLength()==0)
                set(IDC_IR_WIDTH,options.hwhmCmPerAtm);
            if(cell && self) {
                try {
                    if(checked(IDC_IR_STATE_WIDTHS)) SetDlgItemText(IDC_IR_WIDTH,L"");
                    else set(IDC_IR_WIDTH,(water ? WaterSelfWidth : CO2SelfWidth)(number(IDC_IR_TEMPERATURE)));
                }
                catch(const std::invalid_argument&) { SetDlgItemText(IDC_IR_WIDTH,L""); }
            }
            SetDlgItemText(IDC_IR_RES_LABEL,SendDlgItemMessage(IDC_IR_INSTRUMENT,CB_GETCURSEL)==1 ?
                L"First zero (cm^-1)" : L"FWHM (cm^-1)");
            GetDlgItem(IDC_IR_CO2_GRID)->EnableWindow(mp2);
            // Optical rotation also applies to a stick spectrum with the gas cell off.
            GetDlgItem(IDC_IR_WATER_COUPLING)->EnableWindow(water && grid);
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
            CheckDlgButton(IDC_IR_MOLECULAR,options.molecularWidths);
            CheckDlgButton(IDC_IR_MOLECULAR_STATE,options.molecularStateWidths);
            CheckDlgButton(IDC_IR_MOLECULAR_MIXING,options.molecularLineMixing);
            SendDlgItemMessage(IDC_IR_MOMENT_METHOD,CB_SETCURSEL,
                options.moments.method ? int(*options.moments.method)+1 : 0);
            explicitBasis=BasisSets::valid(options.moments.correctionBasis) ?
                options.moments.correctionBasis : BasisSets::augVDZIndex;
            CheckDlgButton(IDC_IR_CAPTURE,water ? options.waterSelfWidth : options.co2SelfWidth);
            CheckDlgButton(IDC_IR_NATURAL,options.naturalCO2);
            CheckDlgButton(IDC_IR_WATER_COUPLING,water && checked(IDC_IR_CO2_GRID) && options.waterCoupling);
            CheckDlgButton(IDC_IR_STATE_WIDTHS,water ? options.waterStateWidths : options.co2StateWidths);
            CheckDlgButton(IDC_IR_LINE_MIXING,water ? options.waterLineMixing : options.co2LineMixing);
            CheckDlgButton(IDC_IR_NITROGEN,options.co2InNitrogen);
            set(IDC_IR_TEMPERATURE,options.temperatureK);
            set(IDC_IR_PRESSURE,options.pressureBar);
            set(IDC_IR_PATH,options.lengthMm);
            set(IDC_IR_FRACTION,options.moleFraction);
            set(IDC_IR_PARTNER_EVEN,options.partnerEvenWeight);
            set(IDC_IR_PARTNER_ODD,options.partnerOddWeight);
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
            add(IDC_IR_MOMENT_METHOD,L"Auto");
            add(IDC_IR_MOMENT_METHOD,L"RHF");
            add(IDC_IR_MOMENT_METHOD,L"MP2");
            add(IDC_IR_MOMENT_METHOD,L"MP2 + [CCSD(T) - MP2]");
            for(const auto& entry:BasisSets::catalog) {
                add(IDC_IR_CORRECTION,entry.name);
                add(IDC_IR_MOMENT_BASIS,entry.name);
            }
            SendDlgItemMessage(IDC_IR_MOMENT_BASIS,CB_SETDROPPEDWIDTH,340);
            SendDlgItemMessage(IDC_IR_CORRECTION,CB_SETCURSEL,options.correctionBasis+1);
            GetDlgItem(IDC_IR_WATER_COUPLING)->ShowWindow(water ? SW_SHOW : SW_HIDE);
            if(water) {
                GetDlgItem(IDC_IR_NATURAL)->ShowWindow(SW_HIDE);
                GetDlgItem(IDC_IR_NITROGEN)->ShowWindow(SW_HIDE);
                // Use the space of the CO2-only balance-gas option for the longer label.
                CRect state(122,129,254,141),mixing(258,129,362,141);
                MapDialogRect(state);
                MapDialogRect(mixing);
                GetDlgItem(IDC_IR_STATE_WIDTHS)->MoveWindow(state);
                GetDlgItem(IDC_IR_LINE_MIXING)->MoveWindow(mixing);
                SetDlgItemText(IDC_IR_CELL_PRESET,L"H2O cell preset");
                SetDlgItemText(IDC_IR_CAPTURE,L"Calculated H2O widths");
                SetDlgItemText(IDC_IR_STATE_WIDTHS,L"State-dependent widths");
                SetDlgItemText(IDC_IR_CELL_HINT,L"Calculated widths require pure water. State-dependent widths and mixing "
                    L"require the H2O grid, VCI rotation and 100-1000 K. Clear calculated widths for a manual value or zero for Doppler only.");
                SetDlgItemText(IDC_IR_GRID_GROUP,L"H2O electronic calculation   |   Calculate");
                SetDlgItemText(IDC_IR_CO2_GRID,L"Use the symmetric H2O grid with relaxed MP2 dipoles");
                SetDlgItemText(IDC_IR_GRID_HINT,L"Choose MP2 and anharmonic IR. Enter O, H, H with equal O-H lengths. "
                    L"All three modes use fixed steps. Large bases may need several GB per job.");
            } else {
                // Use the vacant water-coupling row for the longer CO2 hint.
                CRect hint(15,281,360,316);
                MapDialogRect(hint);
                GetDlgItem(IDC_IR_GRID_HINT)->MoveWindow(hint);
            }
            GetDlgItemText(IDC_IR_CELL_HINT,cellHint);
            CheckDlgButton(IDC_IR_CO2_GRID,mp2 && (water ? options.waterGrid : options.co2Grid));
            SendDlgItemMessage(IDC_IR_PARTNER_XYZ,EM_SETLIMITTEXT,1024*1024);
            SetDlgItemText(IDC_IR_PARTNER_XYZ,CA2W(options.partnerXYZ.c_str(),CP_UTF8));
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
                options=water ? WaterCellPreset() : CO2CellPreset();
                options.naturalCO2=!water && task==PropertyTask::AnharmonicIR;
                options.co2Grid=old.co2Grid;
                options.waterGrid=old.waterGrid;
                options.correctionBasis=old.correctionBasis;
                SetDlgItemText(IDC_IR_PARTNER_XYZ,L"");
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
            if(ready && id==IDC_IR_MOMENT_BASIS && action==CBN_SELCHANGE)
                explicitBasis=int(SendDlgItemMessage(IDC_IR_MOMENT_BASIS,CB_GETCURSEL));
            if(ready && ((id==IDC_IR_TEMPERATURE && action==EN_CHANGE) ||
                         (action==CBN_SELCHANGE && (id==IDC_IR_INSTRUMENT || id==IDC_IR_MOMENT_METHOD ||
                             id==IDC_IR_CORRECTION || id==IDC_IR_MOMENT_BASIS)) ||
                         (action==BN_CLICKED && (id==IDC_IR_MEASURE || id==IDC_IR_CAPTURE || id==IDC_IR_STATE_WIDTHS ||
                             id==IDC_IR_CO2_GRID || id==IDC_IR_MOLECULAR || id==IDC_IR_MOLECULAR_STATE))))
                update();
            return CDialog::OnCommand(w,l);
        }
        void OnOK() override {
            try {
                auto p=options;
                p.enabled=checked(IDC_IR_MEASURE);
                // Keep the switches consistent even if the gas cell is turned
                // off in the same edit that removes the electronic grid.
                p.co2SelfWidth=!water && checked(IDC_IR_CAPTURE);
                p.co2StateWidths=!water && checked(IDC_IR_STATE_WIDTHS);
                p.co2LineMixing=!water && checked(IDC_IR_LINE_MIXING);
                p.co2InNitrogen=!water && checked(IDC_IR_NITROGEN);
                p.naturalCO2=!water && checked(IDC_IR_NATURAL);
                p.waterSelfWidth=water && checked(IDC_IR_CAPTURE);
                p.waterStateWidths=water && checked(IDC_IR_STATE_WIDTHS);
                p.waterLineMixing=water && checked(IDC_IR_LINE_MIXING);
                p.molecularWidths=checked(IDC_IR_MOLECULAR);
                p.molecularStateWidths=checked(IDC_IR_MOLECULAR_STATE);
                p.molecularLineMixing=checked(IDC_IR_MOLECULAR_MIXING);
                const int method=int(SendDlgItemMessage(IDC_IR_MOMENT_METHOD,CB_GETCURSEL));
                p.moments.method.reset();
                if(method) p.moments.method=static_cast<CollisionMomentMethod>(method-1);
                p.moments.correctionBasis=explicitBasis;
                CString partner;
                GetDlgItemText(IDC_IR_PARTNER_XYZ,partner);
                p.partnerXYZ=CW2A(partner,CP_UTF8);
                if(p.enabled) {
                    p.temperatureK=number(IDC_IR_TEMPERATURE);
                    p.pressureBar=number(IDC_IR_PRESSURE);
                    p.moleFraction=number(IDC_IR_FRACTION);
                    if(p.molecularStateWidths && p.partnerXYZ.find_first_not_of(" \t\r\n")!=std::string::npos) {
                        p.partnerEvenWeight=number(IDC_IR_PARTNER_EVEN);
                        p.partnerOddWeight=number(IDC_IR_PARTNER_ODD);
                    }
                    p.lengthMm=number(IDC_IR_PATH);
                    if(!p.molecularWidths)
                        p.hwhmCmPerAtm=p.co2SelfWidth ? CO2SelfWidth(p.temperatureK) :
                            p.waterSelfWidth ? WaterSelfWidth(p.temperatureK) : number(IDC_IR_WIDTH);
                    p.sampleStepCm=number(IDC_IR_SPACING);
                    p.resolutionCm=number(IDC_IR_RESOLUTION);
                    p.sincSquared=SendDlgItemMessage(IDC_IR_INSTRUMENT,CB_GETCURSEL)==1;
                    p.signal=static_cast<InfraredSignal>(SendDlgItemMessage(IDC_IR_OUTPUT,CB_GETCURSEL));
                }
                const bool grid=mp2 && checked(IDC_IR_CO2_GRID);
                p.co2Grid=grid && !water;
                p.waterGrid=grid && water;
                p.waterCoupling=p.waterGrid && checked(IDC_IR_WATER_COUPLING);
                p.fieldPath.clear();
                p.correctionPath.clear();
                if(grid) {
                    if(checked(IDC_IR_USE_ARCHIVE)) {
                        if(baseFile.empty()) throw std::invalid_argument("Choose a saved MP2 field.");
                        p.fieldPath=baseFile;
                        p.correctionPath=deltaFile;
                    } else {
                        p.correctionBasis=int(SendDlgItemMessage(IDC_IR_CORRECTION,CB_GETCURSEL))-1;
                    }
                }
                ValidateInfraredOptions(p);
                if(p.enabled && p.molecularWidths && !p.moments.method && !p.correctionPath.empty() &&
                   !BasisSets::valid(archiveCorrectionIndex(p.correctionPath)))
                    throw std::invalid_argument("Cannot identify the saved correction basis. "
                        "Select the moments method and, for composite moments, the CC basis explicitly.");
                options=p;
                CDialog::OnOK();
            } catch(const std::exception& e) { AfxMessageBox(CString(e.what()),MB_ICONWARNING); }
        }
    public:
        InfraredOptions options;
        InfraredDialog(CWnd* parent,const InfraredOptions& p,bool isMP2,PropertyTask t,bool isWater)
            : CDialog(IDD_IR_OPTIONS,parent),mp2(isMP2),water(isWater),task(t),options(p) {
            if(water) {
                if(options.co2SelfWidth) options.hwhmCmPerAtm=WaterCellPreset().hwhmCmPerAtm;
                options.co2SelfWidth=options.co2StateWidths=options.co2LineMixing=false;
                options.co2InNitrogen=options.naturalCO2=false;
            } else options.waterSelfWidth=options.waterStateWidths=options.waterLineMixing=false;
            if(task!=PropertyTask::AnharmonicIR) options.naturalCO2=false;
            if(task==PropertyTask::RadialIR) options.co2SelfWidth=options.waterSelfWidth=false;
        }
    };
}

bool EditInfraredOptions(CWnd* parent,HartreeFock::InfraredOptions& options,bool mp2Anharmonic,
                         HartreeFock::PropertyTask task,bool water) {
    InfraredDialog dialog(parent,options,mp2Anharmonic,task,water);
    if(dialog.DoModal()!=IDOK) return false;
    options=dialog.options;
    return true;
}

void ConfigureInfraredJob(HartreeFock::PropertyJob& job,const HartreeFock::InfraredOptions& options,
                          CHartreeFockDoc& document,int basisIndex,int diffuseLayers) {
    using namespace HartreeFock;
    if(job.task!=PropertyTask::Infrared && job.task!=PropertyTask::AnharmonicIR &&
       job.task!=PropertyTask::RadialIR) return;
    ValidateInfraredOptions(options);
    if(options.enabled) {
        const auto& molecule=job.surface.molecule;
        if(options.molecularWidths) {
            job.molecularCollisions=true;
            job.moments=options.moments;
            if(!BasisSets::valid(basisIndex))
                throw std::invalid_argument("Select an available basis for the collision calculation.");
            job.molecularBasisName=BasisSets::catalog[basisIndex].file;
            if(diffuseLayers)
                job.molecularBasisName+=" + "+std::to_string(diffuseLayers)+" diffuse layer(s)";
            const bool grid=options.waterGrid || options.co2Grid;
            const bool archived=!options.fieldPath.empty();
            if(job.moments.method==CollisionMomentMethod::Composite ||
               (!job.moments.method && grid && (archived ? !options.correctionPath.empty() : options.correctionBasis>=0))) {
                const int index=job.moments.method ? job.moments.correctionBasis :
                    archived ? archiveCorrectionIndex(options.correctionPath) : options.correctionBasis;
                const auto* correction=document.GetBasis(index);
                if(!correction) throw std::invalid_argument("Select an available CC correction basis for collision moments.");
                // The optical grid only needs two elements. Keep the whole
                // catalog basis for the independent buffer-gas calculation.
                job.momentCorrection=*correction;
                job.momentCorrectionName=BasisSets::catalog[index].file;
            }
            job.partnerXYZ=options.partnerXYZ;
            if(job.partnerXYZ.find_first_not_of(" \t\r\n")!=std::string::npos) {
                const auto* basis=document.GetBasis(basisIndex);
                if(!basis) throw std::invalid_argument("Select an available basis for the collision calculation.");
                job.partnerBasis=*basis;
                job.partnerBasis->spherical=molecule.spherical;
                if(diffuseLayers)
                    for(auto& atom:job.partnerBasis->atoms) Chemistry::Basis::AddDiffuseLayers(atom,diffuseLayers);
            }
        }
        if(options.waterSelfWidth && !SupportsWaterRotation(molecule,job.massesU))
            throw std::invalid_argument("Calculated water widths require symmetric H2-16O. "
                                        "For another molecule, select molecular widths or enter a manual width.");
        if(options.co2SelfWidth && !SupportsCO2Rotation(molecule))
            throw std::invalid_argument("Calculated CO2 widths require neutral, symmetric linear O-C-O. "
                                        "For another molecule, select molecular widths or enter a manual width.");
        if(options.naturalCO2 && (job.task!=PropertyTask::AnharmonicIR ||
           !SupportsNaturalCO2(molecule,job.massesU)))
            throw std::invalid_argument("Natural CO2 requires anharmonic IR of 16O-12C-16O. "
                                        "Clear Masses to use the reference isotopes.");
        if(options.co2StateWidths && (job.task!=PropertyTask::AnharmonicIR ||
           !SupportsCO2Rotation(molecule,job.massesU)))
            throw std::invalid_argument("J-dependent widths require anharmonic IR of symmetric O-C-O with VCI rotation.");
    }
    if(!options.co2Grid && !options.waterGrid) return;
    if(job.task!=PropertyTask::AnharmonicIR || job.surface.method!=PostHFMethod::MP2)
        throw std::invalid_argument("Choose MP2 and anharmonic IR or disable the symmetric grid.");
    if(options.waterGrid) {
        const auto& m=job.surface.molecule;
        if(options.fieldPath.empty() && !m.spherical)
            throw std::invalid_argument("Choose spherical functions for the H2O grid.");
        if(!SupportsWaterRotation(m,job.massesU) || m.atoms[0].Z!=8 ||
           (job.massesU.size() && !job.massesU.isApprox(IsotopeMasses(m),1.e-10)))
            throw std::invalid_argument("The H2O grid needs neutral, bent 16O-1H-1H in that order with equal O-H lengths. "
                                        "Clear Masses to use the reference isotopes.");
    }
    auto& grid=(options.waterGrid ? job.waterGrid : job.co2Grid).emplace();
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
        const int partner=options.waterGrid ? 1 : 6;
        if(!basis || !basis->Supports(partner,8))
            throw std::invalid_argument(options.waterGrid ? "Choose a CCSD(T) - MP2 basis supporting hydrogen and oxygen." :
                                                            "Choose a CCSD(T) - MP2 basis supporting carbon and oxygen.");
        grid.correction.emplace().atoms={*basis->FindAtomByZ(partner),*basis->FindAtomByZ(8)};
        grid.correctionName=BasisSets::catalog[index].file;
    }
}
