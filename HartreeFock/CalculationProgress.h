#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <utility>
#include <mutex>
#include <string>
#include <thread>

namespace CalculationUI {
    using Clock = std::chrono::steady_clock;

    inline CString elapsed(Clock::time_point start)
    {
        const auto seconds = std::chrono::duration_cast<std::chrono::seconds>(Clock::now() - start).count();
        CString time;
        time.Format(L"%02lld:%02lld:%02lld", seconds/3600, seconds/60%60, seconds%60);
        return time;
    }

    // The combo index is the maximum requested concurrency. The dispatcher
    // reduces it further for small grids or memory-intensive electronic jobs.
    inline void fillJobs(CWnd& dialog, int id)
    {
        CComboBox* box = static_cast<CComboBox*>(dialog.GetDlgItem(id));
        box->AddString(L"Auto");
        const auto n = (std::clamp)(std::thread::hardware_concurrency(), 1u, 256u);
        for (unsigned i = 1; i <= n; ++i) box->AddString(std::to_wstring(i).c_str());
        box->SetCurSel(0);
    }

    // Workers publish a small snapshot. Only the dialog timer touches controls.
    class Progress {
        Clock::time_point started = Clock::now();
        std::mutex mutex;
        std::string stage;
        size_t completed = 0, total = 0;
        CString initial;
        bool marquee = false;
        int position = -1;

    public:
        explicit Progress(CString message) : initial(std::move(message)) {}
        std::atomic_bool stop{false};

        void report(const std::string& label, size_t done = 0, size_t count = 0)
        {
            std::lock_guard lock(mutex);
            stage = label;
            completed = done;
            total = count;
        }

        void draw(CWnd& dialog, int barID, int statusID, int detailsID, bool previous, CString extra = {})
        {
            CString status;
            size_t done, count;
            {
                std::lock_guard lock(mutex);
                status = stage.empty() ? initial : CString(stage.c_str());
                done = completed;
                count = total;
            }
            if (stop) status = L"Cancelling...  " + status;
            auto* bar = dialog.GetDlgItem(barID);
            if (marquee != !count) {
                marquee = !count;
                if (marquee) bar->ModifyStyle(0, PBS_MARQUEE);
                bar->SendMessage(PBM_SETMARQUEE, marquee, 35);
                if (!marquee) bar->ModifyStyle(PBS_MARQUEE, 0);
                position = -1;
            }
            if (count) {
                const int percent = int(100. * (std::min)(done, count) / count);
                status.AppendFormat(L"   %zu / %zu   (%d%%)", done, count, percent);
                if (position != percent) bar->SendMessage(PBM_SETPOS, position = percent);
            } else if (done) status.AppendFormat(L"   %zu completed", done);
            CString details = L"Elapsed " + elapsed(started);
            if (previous) details += L"   |   Showing previous results";
            if (!extra.IsEmpty()) status += L"\r\n" + extra;
            CString current;
            dialog.GetDlgItemText(statusID, current);
            if (status != current) dialog.SetDlgItemText(statusID, status);
            dialog.GetDlgItemText(detailsID, current);
            if (details != current) dialog.SetDlgItemText(detailsID, details);
        }
    };

    inline void showProgress(CWnd& dialog, int barID, int detailsID, bool busy)
    {
        if (!busy) {
            auto* bar = dialog.GetDlgItem(barID);
            bar->SendMessage(PBM_SETMARQUEE, FALSE, 0);
            bar->ModifyStyle(PBS_MARQUEE, 0);
            bar->SendMessage(PBM_SETPOS, 0);
        }
        for (int id : {barID, detailsID})
            dialog.GetDlgItem(id)->ShowWindow(busy ? SW_SHOW : SW_HIDE);
        dialog.GetDlgItem(IDCANCEL)->EnableWindow(TRUE);
        dialog.SetDlgItemText(IDCANCEL, busy ? L"Cancel" : L"Close");
    }
}
