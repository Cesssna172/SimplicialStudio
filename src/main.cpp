#include "topology.hpp"
// Windows and COM headers must precede GDI+ and OpenGL in MinGW.
// clang-format off
#include <windows.h>
#include <windowsx.h>
#include <objidl.h>
#include <gdiplus.h>
#include <commdlg.h>
#include <GL/gl.h>
#include <GL/glu.h>
// clang-format on
#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <optional>
#include <sstream>
#include <thread>

using namespace Gdiplus;
using topo::Complex;
using topo::Simplex;
using topo::Vec3;
namespace {
const Color bg(255, 12, 16, 24), panel(255, 19, 25, 36), raised(255, 27, 35, 48), line(255, 42, 52, 68);
const Color ink(255, 231, 237, 245), muted(255, 137, 153, 176), accent(255, 102, 226, 207),
    gold(255, 255, 190, 103);
HWND window = nullptr, glWindow = nullptr;
HINSTANCE instance;
HDC glDC = nullptr;
HGLRC glRC = nullptr;
int width = 1500, height = 930;
RectF viewRect;
std::wstring rendererName;
std::wstring wide(const std::string &s) {
  if (s.empty())
    return {};
  int n = MultiByteToWideChar(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), nullptr, 0);
  std::wstring out(n, 0);
  MultiByteToWideChar(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), out.data(), n);
  return out;
}
std::string utf8(const std::wstring &s) {
  if (s.empty())
    return {};
  int n = WideCharToMultiByte(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), nullptr, 0, nullptr, nullptr);
  std::string out(n, 0);
  WideCharToMultiByte(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), out.data(), n, nullptr, nullptr);
  return out;
}
std::wstring number(std::size_t n) {
  return std::to_wstring(n);
}
void text(Graphics &g, const std::wstring &s, float x, float y, float w, float h, float size = 14,
          Color color = ink, bool bold = false, bool wrap = false) {
  FontFamily family(L"Segoe UI");
  Font font(&family, size, bold ? FontStyleBold : FontStyleRegular, UnitPixel);
  SolidBrush brush(color);
  StringFormat format;
  if (!wrap)
    format.SetFormatFlags(StringFormatFlagsNoWrap);
  format.SetTrimming(StringTrimmingEllipsisCharacter);
  g.DrawString(s.c_str(), -1, &font, RectF(x, y, w, h), &format, &brush);
}
void box(Graphics &g, RectF r, Color fill, float radius = 10, Color border = Color(0, 0, 0, 0)) {
  GraphicsPath path;
  float d = radius * 2;
  path.AddArc(r.X, r.Y, d, d, 180, 90);
  path.AddArc(r.GetRight() - d, r.Y, d, d, 270, 90);
  path.AddArc(r.GetRight() - d, r.GetBottom() - d, d, d, 0, 90);
  path.AddArc(r.X, r.GetBottom() - d, d, d, 90, 90);
  path.CloseFigure();
  SolidBrush brush(fill);
  g.FillPath(&brush, &path);
  if (border.GetA()) {
    Pen pen(border, 1);
    g.DrawPath(&pen, &path);
  }
}
void rule(Graphics &g, float x, float y, float w) {
  Pen pen(line);
  g.DrawLine(&pen, x, y, x + w, y);
}
std::wstring groupText(const topo::Group &group, int prime) {
  std::wstring out;
  if (group.freeRank) {
    out = prime ? L"F" + number(prime) : L"ℤ";
    if (group.freeRank > 1)
      out += L"^" + number(group.freeRank);
  }
  for (const auto &t : group.torsion) {
    if (!out.empty())
      out += L" ⊕ ";
    out += L"ℤ/" + wide(t);
  }
  return out.empty() ? L"0" : out;
}
struct Preset {
  const char *key;
  const wchar_t *name;
  const wchar_t *symbol;
  int parameter;
  const wchar_t *parameterName;
};
const std::vector<Preset> presets = {{"point", L"Точка", L"•", 0, L""},
                                     {"interval", L"Отрезок", L"I", 1, L""},
                                     {"circle", L"Окружность", L"S¹", 12, L"Число вершин"},
                                     {"disk", L"Диск", L"D²", 12, L"Вершин на границе"},
                                     {"sphere", L"Сфера Sⁿ", L"Sⁿ", 2, L"Размерность n"},
                                     {"torus", L"Тор", L"T²", 8, L"Размер сетки"},
                                     {"rp2", L"Проективная плоскость", L"ℝP²", 2, L""},
                                     {"mobius", L"Лента Мёбиуса", L"M", 12, L"Длина сетки"},
                                     {"klein", L"Бутылка Клейна", L"K²", 8, L"Размер сетки"},
                                     {"simplex", L"Симплекс Δⁿ", L"Δⁿ", 3, L"Размерность n"},
                                     {"boundary", L"Граница симплекса", L"∂Δ", 3, L"Размерность симплекса"}};
struct Space {
  Complex k, a;
  std::wstring title;
  std::map<int, Vec3> layout;
  std::vector<Simplex> selection;
  std::vector<topo::Collapse> collapseLog;
  std::vector<topo::EdgeContraction> contractionLog;
  Vec3 offset{};
  int activePreset = -1, parameter = 2;
  bool relative = false;
  unsigned long long id = 0, revision = 0;
};
struct Snapshot {
  std::vector<Space> spaces;
  std::size_t active;
};
struct Calculation {
  std::atomic<bool> cancel{false}, done{false};
  topo::Homology result;
  std::string error;
};
struct ReductionJob {
  std::atomic<bool> cancel{false}, done{false};
  Complex result;
  topo::Reduction report;
  std::string error;
  unsigned long long id = 0, revision = 0;
  std::size_t before = 0;
};
struct App {
  std::vector<Space> spaces;
  std::size_t active = 0;
  unsigned long long nextId = 1;
  std::wstring message =
      L"Перетащите пространство из библиотеки на плоскость. Нижняя панель поддерживает мультивыбор.";
  std::vector<Snapshot> undo, redo;
  std::optional<topo::Homology> result;
  std::shared_ptr<Calculation> job;
  std::shared_ptr<ReductionJob> reduction;
  int prime = 0, pickDimension = 0, simplexScroll = 0, groupScroll = 0, listDimension = -1;
  bool allCells = true, faces = true, labels = false, transparent = false, grid = true, error = false,
       moveObjects = true, multiSelect = true, reverseGlue = false;
  double yaw = -24, pitch = 56, distance = 10, panX = 0, panY = 0;
  bool dragging = false, panning = false, moved = false;
  int movingObject = -1, paletteDrag = -1;
  bool moveRecorded = false;
  Vec3 moveOrigin{}, floorStart{};
  std::optional<Vec3> dropPreview;
  POINT dragStart{}, lastMouse{};
} app;
Space &space() {
  return app.spaces.at(app.active);
}
Vec3 sceneFocus{0, 0, .7};
void activate(std::size_t index);
void addSpace(Complex k, const std::wstring &title, std::optional<Vec3> at = std::nullopt,
              bool record = true);
struct Hit {
  RectF rect;
  int action;
  Simplex simplex;
};
std::vector<Hit> hits;
int hovered = -1;
enum Action {
  AUndo = 1,
  ARedo,
  AOpen,
  ASave,
  AHelp,
  ACoeff,
  ARelative,
  ALabels,
  AFaces,
  ATransparent,
  AGrid,
  AResetCamera,
  APickVertex,
  APickEdge,
  APickFace,
  AAllCells,
  AEdit,
  AAdd,
  ADelete,
  AMarkA,
  AClearA,
  ACone,
  ASuspension,
  ASubdivision,
  ACollapse,
  ASimplify,
  AProduct,
  AWedge,
  AJoin,
  ASum,
  AUnion,
  AQuotient,
  ASkeleton,
  AStoreB,
  AEditB,
  AParameter,
  AMinus,
  APlus,
  AExportResults,
  ACancel,
  AMoveObjects,
  AMultiSelect,
  AClearSelection,
  AGlue,
  AReverseGlue,
  AObjects,
  ACloneObject,
  ARemoveObject,
  AListDimension,
  ASubdivisionMenu,
  ATriangleSplit,
  AGlueSelected,
  ASelect = 100,
  APreset = 1000,
  AObject = 2000
};
void redraw() {
  InvalidateRect(window, nullptr, FALSE);
  if (glWindow)
    InvalidateRect(glWindow, nullptr, FALSE);
}
void message(const std::wstring &s, bool error = false) {
  app.message = s;
  app.error = error;
  redraw();
}
void button(Graphics &g, RectF r, const std::wstring &label, int action, bool active = false,
            bool enabled = true, float size = 13) {
  Color fill = active ? Color(255, 30, 67, 65) : (action == hovered ? Color(255, 38, 49, 65) : raised);
  box(g, r, fill, 7, active ? Color(255, 61, 126, 116) : Color(0, 0, 0, 0));
  text(g, label, r.X + 10, r.Y + (r.Height - size) / 2 - 2, r.Width - 17, r.Height, size,
       enabled ? (active ? accent : ink) : muted, active);
  if (enabled)
    hits.push_back({r, action, {}});
}
Snapshot snapshot() {
  return {app.spaces, app.active};
}
void remember() {
  app.undo.push_back(snapshot());
  if (app.undo.size() > 24)
    app.undo.erase(app.undo.begin());
  app.redo.clear();
}
void calculate() {
  if (app.job)
    app.job->cancel = true;
  app.result.reset();
  app.groupScroll = 0;
  auto job = std::make_shared<Calculation>();
  app.job = job;
  Complex k = space().k, a = space().a;
  int prime = app.prime;
  bool relative = space().relative;
  std::thread([job, k = std::move(k), a = std::move(a), prime, relative] {
    try {
      job->result = topo::compute(k, prime, relative ? &a : nullptr, &job->cancel);
    } catch (const std::exception &e) {
      job->error = e.what();
    }
    job->done.store(true, std::memory_order_release);
  }).detach();
}
void layoutVertices() {
  space().layout.clear();
  auto vertices = space().k.vertices();
  int n = static_cast<int>(vertices.size());
  if (!n)
    return;
  for (int i = 0; i < n; ++i) {
    int v = vertices[i];
    if (space().k.positions.count(v))
      space().layout[v] = space().k.positions.at(v);
    else {
      double z = 1 - 2 * (i + .5) / n, r = std::sqrt(1 - z * z), angle = i * 2.399963;
      space().layout[v] = {1.8 * r * std::cos(angle), 1.8 * r * std::sin(angle), 1.8 * z};
    }
  }
  Vec3 center;
  for (auto [v, p] : space().layout) {
    (void)v;
    center.x += p.x / n;
    center.y += p.y / n;
    center.z += p.z / n;
  }
  double radius = .001;
  for (auto &entry : space().layout) {
    auto &p = entry.second;
    p.x -= center.x;
    p.y -= center.y;
    p.z -= center.z;
    radius = std::max(radius, std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z));
  }
  for (auto &entry : space().layout) {
    auto &p = entry.second;
    p.x *= 1.8 / radius;
    p.y *= 1.8 / radius;
    p.z *= 1.8 / radius;
  }
  double bottom = 0;
  for (auto [v, p] : space().layout) {
    (void)v;
    bottom = std::min(bottom, p.z);
  }
  space().offset.z = .06 - bottom;
}
void fitScene() {
  if (app.spaces.empty())
    return;
  sceneFocus = {0, 0, .8};
  for (const auto &object : app.spaces) {
    sceneFocus.x += object.offset.x / app.spaces.size();
    sceneFocus.y += object.offset.y / app.spaces.size();
  }
  const double radians = 3.14159265358979323846 / 180;
  double cy = std::cos(app.yaw * radians), sy = std::sin(app.yaw * radians),
         cp = std::cos(app.pitch * radians), sp = std::sin(app.pitch * radians);
  double aspect = viewRect.Height > 0 ? viewRect.Width / viewRect.Height : 2.4;
  double tangent = std::tan(18.5 * radians), needed = 0;
  // Fit the projected geometry, rather than a sphere enclosing the whole scene.
  // Widely separated objects therefore stay legible in a wide viewport.
  for (const auto &object : app.spaces)
    for (auto [v, p] : object.layout) {
      (void)v;
      double x = p.x + object.offset.x - sceneFocus.x, y = p.y + object.offset.y - sceneFocus.y,
             z = p.z + object.offset.z - sceneFocus.z;
      double rx = cy * x - sy * y, ry = sy * x + cy * y, py = cp * ry + sp * z, pz = -sp * ry + cp * z;
      needed = std::max(needed, pz + std::max(std::abs(py) / tangent, std::abs(rx) / (tangent * aspect)));
    }
  app.distance = std::max(7., needed * 1.12 + .5);
  app.panX = app.panY = 0;
}
void activate(std::size_t index) {
  if (index >= app.spaces.size() || index == app.active)
    return;
  app.active = index;
  app.simplexScroll = 0;
  calculate();
  redraw();
}
void addSpace(Complex k, const std::wstring &title, std::optional<Vec3> at, bool record) {
  if (app.spaces.size() >= 24)
    throw std::runtime_error("The scene supports at most 24 spaces");
  if (record)
    remember();
  if (app.spaces.size() == 1 && space().k.cells.empty())
    app.spaces.clear();
  Space object;
  object.k = std::move(k);
  object.title = title;
  object.id = app.nextId++;
  if (at)
    object.offset = *at;
  else if (!app.spaces.empty()) {
    auto n = app.spaces.size();
    object.offset = {static_cast<double>(n % 4) * 4.5, static_cast<double>(n / 4) * 4.5, 0};
  }
  app.spaces.push_back(std::move(object));
  app.active = app.spaces.size() - 1;
  layoutVertices();
  app.simplexScroll = 0;
  if (!at)
    fitScene();
  calculate();
  redraw();
}
void replace(Complex k, const std::wstring &title, bool record = true) {
  if (record)
    remember();
  space().k = std::move(k);
  space().title = title;
  space().a = Complex{};
  space().selection.clear();
  space().relative = false;
  app.simplexScroll = 0;
  space().activePreset = -1;
  space().collapseLog.clear();
  space().contractionLog.clear();
  ++space().revision;
  layoutVertices();
  calculate();
  redraw();
}
void restore(const Snapshot &s) {
  if (app.reduction)
    app.reduction->cancel = true;
  app.reduction.reset();
  app.spaces = s.spaces;
  app.active = s.active;
  app.simplexScroll = 0;
  fitScene();
  calculate();
  redraw();
}
struct EditDialog {
  std::wstring title, hint, initial, result;
  HWND edit = nullptr;
  bool accepted = false, compact = false;
};
LRESULT CALLBACK editProc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
  auto *state = reinterpret_cast<EditDialog *>(GetWindowLongPtr(hwnd, GWLP_USERDATA));
  switch (msg) {
  case WM_CREATE: {
    state = static_cast<EditDialog *>(reinterpret_cast<CREATESTRUCT *>(lp)->lpCreateParams);
    SetWindowLongPtr(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    HFONT font =
        CreateFontW(-17, 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                    CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, DEFAULT_PITCH, L"Segoe UI");
    auto label = CreateWindowW(L"STATIC", state->hint.c_str(), WS_CHILD | WS_VISIBLE, 20, 16, 710, 70, hwnd,
                               nullptr, instance, nullptr);
    DWORD editStyle = WS_CHILD | WS_VISIBLE | WS_TABSTOP | ES_AUTOHSCROLL;
    if (!state->compact)
      editStyle |= WS_VSCROLL | WS_HSCROLL | ES_MULTILINE | ES_WANTRETURN | ES_AUTOVSCROLL;
    state->edit =
        CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", state->initial.c_str(), editStyle, 20, 90, 710,
                        state->compact ? 32 : 400, hwnd, reinterpret_cast<HMENU>(101), instance, nullptr);
    auto ok = CreateWindowW(L"BUTTON", L"Применить", WS_CHILD | WS_VISIBLE | WS_TABSTOP | BS_DEFPUSHBUTTON,
                            480, state->compact ? 146 : 510, 120, 34, hwnd, reinterpret_cast<HMENU>(IDOK),
                            instance, nullptr);
    auto cancel = CreateWindowW(L"BUTTON", L"Отмена", WS_CHILD | WS_VISIBLE | WS_TABSTOP, 610,
                                state->compact ? 146 : 510, 120, 34, hwnd, reinterpret_cast<HMENU>(IDCANCEL),
                                instance, nullptr);
    for (HWND control : {label, state->edit, ok, cancel})
      SendMessageW(control, WM_SETFONT, reinterpret_cast<WPARAM>(font), TRUE);
    SetPropW(hwnd, L"font", font);
    SendMessageW(state->edit, EM_SETLIMITTEXT, 3000000, 0);
    if (state->compact)
      SendMessageW(state->edit, EM_SETSEL, 0, -1);
    SetFocus(state->edit);
    return 0;
  }
  case WM_COMMAND:
    if (LOWORD(wp) == IDOK) {
      int n = GetWindowTextLengthW(state->edit);
      state->result.resize(n + 1);
      GetWindowTextW(state->edit, state->result.data(), n + 1);
      state->result.resize(n);
      state->accepted = true;
      DestroyWindow(hwnd);
      return 0;
    } else if (LOWORD(wp) == IDCANCEL) {
      DestroyWindow(hwnd);
      return 0;
    }
    break;
  case WM_CLOSE:
    DestroyWindow(hwnd);
    return 0;
  case WM_DESTROY:
    DeleteObject(GetPropW(hwnd, L"font"));
    RemovePropW(hwnd, L"font");
    return 0;
  }
  return DefWindowProcW(hwnd, msg, wp, lp);
}
std::optional<std::wstring> edit(const std::wstring &title, const std::wstring &hint,
                                 const std::wstring &initial, bool compact = false) {
  EditDialog state{title, hint, initial, {}, nullptr, false, compact};
  // Native multiline EDIT expects CRLF; a bare LF is not drawn as a line break.
  state.initial.clear();
  for (std::size_t i = 0; i < initial.size(); ++i) {
    if (initial[i] == L'\n' && (i == 0 || initial[i - 1] != L'\r'))
      state.initial += L'\r';
    state.initial += initial[i];
  }
  RECT parent;
  GetWindowRect(window, &parent);
  HWND dialog = CreateWindowExW(WS_EX_DLGMODALFRAME, L"SimplicialEdit", title.c_str(),
                                WS_POPUP | WS_CAPTION | WS_SYSMENU,
                                parent.left + std::max(0L, (parent.right - parent.left - 770) / 2),
                                parent.top + 50, 770, compact ? 230 : 600, window, nullptr, instance, &state);
  EnableWindow(window, FALSE);
  ShowWindow(dialog, SW_SHOW);
  MSG msg;
  while (IsWindow(dialog) && GetMessageW(&msg, nullptr, 0, 0) > 0) {
    if (!IsDialogMessageW(dialog, &msg)) {
      TranslateMessage(&msg);
      DispatchMessageW(&msg);
    }
  }
  EnableWindow(window, TRUE);
  SetForegroundWindow(window);
  redraw();
  return state.accepted ? std::optional<std::wstring>(state.result) : std::nullopt;
}
struct OperandDialog {
  HWND a = nullptr, b = nullptr, keep = nullptr;
  int first = 0, second = 0;
  bool accepted = false, retain = true;
};
LRESULT CALLBACK operandProc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
  auto *state = reinterpret_cast<OperandDialog *>(GetWindowLongPtr(hwnd, GWLP_USERDATA));
  if (msg == WM_CREATE) {
    state = static_cast<OperandDialog *>(reinterpret_cast<CREATESTRUCT *>(lp)->lpCreateParams);
    SetWindowLongPtr(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    auto label =
        CreateWindowW(L"STATIC",
                      L"Выберите два пространства сцены. Результат появится отдельным объектом.\nДля букета "
                      L"и суммы используются выбранные вершины / максимальные симплексы.",
                      WS_CHILD | WS_VISIBLE, 20, 16, 650, 55, hwnd, nullptr, instance, nullptr);
    state->a =
        CreateWindowW(L"COMBOBOX", L"", WS_CHILD | WS_VISIBLE | WS_TABSTOP | CBS_DROPDOWNLIST | WS_VSCROLL,
                      20, 82, 650, 340, hwnd, reinterpret_cast<HMENU>(101), instance, nullptr);
    state->b =
        CreateWindowW(L"COMBOBOX", L"", WS_CHILD | WS_VISIBLE | WS_TABSTOP | CBS_DROPDOWNLIST | WS_VSCROLL,
                      20, 133, 650, 340, hwnd, reinterpret_cast<HMENU>(102), instance, nullptr);
    for (std::size_t i = 0; i < app.spaces.size(); ++i) {
      auto s = number(i + 1) + L". " + app.spaces[i].title + L"    [dim " +
               std::to_wstring(app.spaces[i].k.dimension()) + L", " + number(app.spaces[i].k.cells.size()) +
               L" симплексов]";
      SendMessageW(state->a, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(s.c_str()));
      SendMessageW(state->b, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(s.c_str()));
    }
    SendMessageW(state->a, CB_SETCURSEL, state->first, 0);
    SendMessageW(state->b, CB_SETCURSEL, state->second, 0);
    state->keep = CreateWindowW(L"BUTTON", L"Оставить исходные пространства на сцене",
                                WS_CHILD | WS_VISIBLE | WS_TABSTOP | BS_AUTOCHECKBOX, 20, 190, 650, 28, hwnd,
                                nullptr, instance, nullptr);
    SendMessageW(state->keep, BM_SETCHECK, BST_CHECKED, 0);
    auto ok = CreateWindowW(L"BUTTON", L"Построить", WS_CHILD | WS_VISIBLE | WS_TABSTOP | BS_DEFPUSHBUTTON,
                            400, 243, 125, 34, hwnd, reinterpret_cast<HMENU>(IDOK), instance, nullptr);
    auto cancel = CreateWindowW(L"BUTTON", L"Отмена", WS_CHILD | WS_VISIBLE | WS_TABSTOP, 540, 243, 130, 34,
                                hwnd, reinterpret_cast<HMENU>(IDCANCEL), instance, nullptr);
    HFONT font =
        CreateFontW(-17, 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                    CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, DEFAULT_PITCH, L"Segoe UI");
    SetPropW(hwnd, L"font", font);
    for (HWND control : {label, state->a, state->b, state->keep, ok, cancel})
      SendMessageW(control, WM_SETFONT, reinterpret_cast<WPARAM>(font), TRUE);
    SetFocus(state->a);
    return 0;
  }
  if (msg == WM_COMMAND && LOWORD(wp) == IDOK) {
    state->first = static_cast<int>(SendMessageW(state->a, CB_GETCURSEL, 0, 0));
    state->second = static_cast<int>(SendMessageW(state->b, CB_GETCURSEL, 0, 0));
    state->retain = SendMessageW(state->keep, BM_GETCHECK, 0, 0) == BST_CHECKED;
    state->accepted = state->first >= 0 && state->second >= 0;
    DestroyWindow(hwnd);
    return 0;
  }
  if (msg == WM_CLOSE || (msg == WM_COMMAND && LOWORD(wp) == IDCANCEL)) {
    DestroyWindow(hwnd);
    return 0;
  }
  if (msg == WM_DESTROY) {
    DeleteObject(GetPropW(hwnd, L"font"));
    RemovePropW(hwnd, L"font");
    return 0;
  }
  return DefWindowProcW(hwnd, msg, wp, lp);
}
std::optional<OperandDialog> operands(const std::wstring &title) {
  OperandDialog state;
  state.first = static_cast<int>(app.active);
  state.second = app.spaces.size() > 1 ? static_cast<int>((app.active + 1) % app.spaces.size()) : 0;
  RECT rect;
  GetWindowRect(window, &rect);
  auto hwnd = CreateWindowExW(WS_EX_DLGMODALFRAME, L"SimplicialOperands", title.c_str(),
                              WS_POPUP | WS_CAPTION | WS_SYSMENU, rect.left + 150, rect.top + 110, 710, 335,
                              window, nullptr, instance, &state);
  EnableWindow(window, FALSE);
  ShowWindow(hwnd, SW_SHOW);
  MSG msg;
  while (IsWindow(hwnd) && GetMessageW(&msg, nullptr, 0, 0) > 0)
    if (!IsDialogMessageW(hwnd, &msg)) {
      TranslateMessage(&msg);
      DispatchMessageW(&msg);
    }
  EnableWindow(window, TRUE);
  SetForegroundWindow(window);
  redraw();
  return state.accepted ? std::optional<OperandDialog>(state) : std::nullopt;
}
std::optional<std::wstring> fileDialog(bool save, const wchar_t *extension = L"sstudio") {
  wchar_t file[32768] = L"";
  OPENFILENAMEW ofn{};
  ofn.lStructSize = sizeof(ofn);
  ofn.hwndOwner = window;
  ofn.lpstrFile = file;
  ofn.nMaxFile = 32768;
  ofn.lpstrFilter =
      L"Сцена Studio (*.sstudio)\0*.sstudio\0Комплекс (*.simp;*.txt)\0*.simp;*.txt\0Все файлы\0*.*\0\0";
  ofn.lpstrDefExt = extension;
  ofn.Flags = OFN_EXPLORER | OFN_NOCHANGEDIR | (save ? OFN_OVERWRITEPROMPT : OFN_FILEMUSTEXIST);
  if (save ? GetSaveFileNameW(&ofn) : GetOpenFileNameW(&ofn))
    return std::wstring(file);
  return std::nullopt;
}
std::string readFile(const std::wstring &path) {
  std::ifstream f(std::filesystem::path(path), std::ios::binary);
  if (!f)
    throw std::runtime_error("Cannot open file");
  f.seekg(0, std::ios::end);
  if (f.tellg() > 32000000)
    throw std::runtime_error("Input exceeds 32 MB");
  f.seekg(0);
  std::ostringstream s;
  s << f.rdbuf();
  return s.str();
}
void writeFile(const std::wstring &path, const std::string &value) {
  std::ofstream f(std::filesystem::path(path), std::ios::binary);
  if (!f)
    throw std::runtime_error("Cannot write file");
  f << value;
  if (!f)
    throw std::runtime_error("Write failed");
}
struct Projected {
  double x, y, z;
};
std::vector<std::map<int, Projected>> projectedObjects;
GLdouble viewModel[16]{}, viewProjection[16]{};
GLint viewViewport[4]{};
const Space *renderedSpace = nullptr;
Color objectColor(std::size_t i) {
  const Color colors[] = {Color(255, 85, 191, 185),  Color(255, 165, 143, 224), Color(255, 225, 164, 101),
                          Color(255, 112, 164, 228), Color(255, 212, 126, 160), Color(255, 152, 196, 116)};
  return colors[i % 6];
}
std::optional<Vec3> floorPoint(int x, int y) {
  if (viewViewport[2] < 1 || viewViewport[3] < 1)
    return std::nullopt;
  Vec3 rayStart, rayEnd;
  double sy = viewViewport[3] - y;
  if (!gluUnProject(x, sy, 0, viewModel, viewProjection, viewViewport, &rayStart.x, &rayStart.y,
                    &rayStart.z) ||
      !gluUnProject(x, sy, 1, viewModel, viewProjection, viewViewport, &rayEnd.x, &rayEnd.y, &rayEnd.z))
    return std::nullopt;
  double dz = rayEnd.z - rayStart.z;
  if (std::abs(dz) < 1e-8)
    return std::nullopt;
  double t = -rayStart.z / dz;
  if (t < 0 || t > 1)
    return std::nullopt;
  Vec3 p{rayStart.x + t * (rayEnd.x - rayStart.x), rayStart.y + t * (rayEnd.y - rayStart.y), 0};
  if (std::hypot(p.x, p.y) > 100)
    return std::nullopt;
  return p;
}
GLuint fontLists = 0;
void glColor(Color c, float alpha = 1) {
  glColor4f(c.GetR() / 255.f, c.GetG() / 255.f, c.GetB() / 255.f, alpha);
}
bool highlighted(const Simplex &face) {
  for (const auto &s : renderedSpace->selection)
    if (topo::subset(face, s))
      return true;
  return false;
}
void vertex(int v) {
  auto p = renderedSpace->layout.at(v);
  glVertex3d(p.x, p.y, p.z);
}
void triangle(const Simplex &s) {
  auto a = renderedSpace->layout.at(s[0]), b = renderedSpace->layout.at(s[1]),
       c = renderedSpace->layout.at(s[2]);
  double ux = b.x - a.x, uy = b.y - a.y, uz = b.z - a.z, vx = c.x - a.x, vy = c.y - a.y, vz = c.z - a.z;
  double nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx,
         length = std::sqrt(nx * nx + ny * ny + nz * nz);
  if (length < 1e-10)
    return;
  glNormal3d(nx / length, ny / length, nz / length);
  vertex(s[0]);
  vertex(s[1]);
  vertex(s[2]);
}
void renderObject(const Space &object, std::size_t objectIndex) {
  renderedSpace = &object;
  auto &projected = projectedObjects[objectIndex];
  auto triangles = object.k.inDimension(2);
  GLdouble model[16], projection[16];
  GLint viewport[4];
  glGetDoublev(GL_MODELVIEW_MATRIX, model);
  glGetDoublev(GL_PROJECTION_MATRIX, projection);
  glGetIntegerv(GL_VIEWPORT, viewport);
  projected.clear();
  for (auto [v, p] : object.layout) {
    Projected q;
    gluProject(p.x, p.y, p.z, model, projection, viewport, &q.x, &q.y, &q.z);
    q.y = viewport[3] - q.y;
    projected[v] = q;
  }
  if (app.transparent)
    std::sort(triangles.begin(), triangles.end(), [&projected](const auto &a, const auto &b) {
      double za = 0, zb = 0;
      for (int v : a)
        za += projected[v].z;
      for (int v : b)
        zb += projected[v].z;
      return za > zb;
    });
  if (app.faces) {
    glEnable(GL_POLYGON_OFFSET_FILL);
    glPolygonOffset(1, 1);
    if (app.transparent)
      glDepthMask(GL_FALSE);
    glBegin(GL_TRIANGLES);
    for (const auto &s : triangles) {
      glColor(highlighted(s) ? gold
                             : (object.a.contains(s) ? Color(255, 180, 148, 247) : objectColor(objectIndex)),
              app.transparent ? .28f : 1.f);
      triangle(s);
    }
    glEnd();
    glDepthMask(GL_TRUE);
    glDisable(GL_POLYGON_OFFSET_FILL);
  }
  glDisable(GL_LIGHTING);
  glLineWidth(1.25f);
  glBegin(GL_LINES);
  auto edges = object.k.inDimension(1);
  for (const auto &s : edges) {
    glColor(highlighted(s) ? gold
                           : (object.a.contains(s) ? Color(255, 182, 154, 252) : Color(255, 111, 225, 211)),
            highlighted(s) ? 1.f : .65f);
    vertex(s[0]);
    vertex(s[1]);
  }
  glEnd();
  glLineWidth(3);
  glColor(gold);
  glBegin(GL_LINES);
  for (const auto &s : edges)
    if (highlighted(s)) {
      vertex(s[0]);
      vertex(s[1]);
    }
  glEnd();
  glEnable(GL_POINT_SMOOTH);
  glPointSize(object.k.vertices().size() > 150 ? 3.5f : 6.f);
  glBegin(GL_POINTS);
  for (int v : object.k.vertices()) {
    glColor(highlighted({v})
                ? gold
                : (object.a.contains({v}) ? Color(255, 195, 168, 255) : Color(255, 193, 248, 237)));
    vertex(v);
  }
  glEnd();
  if (app.labels && object.k.vertices().size() <= 300 && fontLists) {
    glColor(ink);
    for (int v : object.k.vertices()) {
      auto p = object.layout.at(v);
      glRasterPos3d(p.x + .035, p.y + .035, p.z + .035);
      std::string s = std::to_string(v);
      glListBase(fontLists);
      glCallLists(static_cast<GLsizei>(s.size()), GL_UNSIGNED_BYTE, s.data());
    }
  }
}
void renderGL() {
  if (!glRC || !glWindow)
    return;
  wglMakeCurrent(glDC, glRC);
  RECT rect;
  GetClientRect(glWindow, &rect);
  int w = rect.right, h = rect.bottom;
  if (w < 1 || h < 1)
    return;
  glViewport(0, 0, w, h);
  glClearColor(.055f, .077f, .112f, 1);
  glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity();
  gluPerspective(37, static_cast<double>(w) / h, .1, 100);
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity();
  glTranslated(app.panX, app.panY, -app.distance);
  glRotated(-app.pitch, 1, 0, 0);
  glRotated(app.yaw, 0, 0, 1);
  glTranslated(-sceneFocus.x, -sceneFocus.y, -sceneFocus.z);
  glEnable(GL_DEPTH_TEST);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glDisable(GL_LIGHTING);
  if (app.grid) {
    glLineWidth(1);
    glColor4f(.22f, .30f, .39f, .18f);
    glBegin(GL_LINES);
    for (int i = -60; i <= 60; ++i) {
      double p = i * .35;
      glVertex3d(p, -21.0, 0.0);
      glVertex3d(p, 21.0, 0.0);
      glVertex3d(-21.0, p, 0.0);
      glVertex3d(21.0, p, 0.0);
    }
    glEnd();
  }
  glEnable(GL_LIGHTING);
  glEnable(GL_LIGHT0);
  glEnable(GL_LIGHT1);
  glEnable(GL_COLOR_MATERIAL);
  glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
  glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);
  GLfloat ambient[] = {.32f, .36f, .42f, 1}, light0[] = {.78f, .86f, 1, 1}, light1[] = {.25f, .40f, .48f, 1},
          pos0[] = {3, -4, 6, 0}, pos1[] = {-3, 3, 2, 0};
  glLightModelfv(GL_LIGHT_MODEL_AMBIENT, ambient);
  glLightfv(GL_LIGHT0, GL_DIFFUSE, light0);
  glLightfv(GL_LIGHT0, GL_POSITION, pos0);
  glLightfv(GL_LIGHT1, GL_DIFFUSE, light1);
  glLightfv(GL_LIGHT1, GL_POSITION, pos1);
  glGetDoublev(GL_MODELVIEW_MATRIX, viewModel);
  glGetDoublev(GL_PROJECTION_MATRIX, viewProjection);
  glGetIntegerv(GL_VIEWPORT, viewViewport);
  projectedObjects.resize(app.spaces.size());
  glDisable(GL_LIGHTING);
  glLineWidth(1);
  for (std::size_t i = 0; i < app.spaces.size(); ++i) {
    auto p = app.spaces[i].offset;
    glColor(objectColor(i), i == app.active ? .65f : .2f);
    glBegin(GL_LINE_LOOP);
    for (int a = 0; a < 64; ++a) {
      double t = a * 6.28318530718 / 64;
      glVertex3d(p.x + 2 * std::cos(t), p.y + 2 * std::sin(t), .015);
    }
    glEnd();
  }
  if (app.dropPreview) {
    auto p = *app.dropPreview;
    glColor(gold);
    glLineWidth(3);
    glBegin(GL_LINE_LOOP);
    for (int a = 0; a < 64; ++a) {
      double t = a * 6.28318530718 / 64;
      glVertex3d(p.x + 1.6 * std::cos(t), p.y + 1.6 * std::sin(t), .025);
    }
    glEnd();
  }
  for (std::size_t i = 0; i < app.spaces.size(); ++i) {
    const auto &object = app.spaces[i];
    glPushMatrix();
    glTranslated(object.offset.x, object.offset.y, object.offset.z);
    glEnable(GL_LIGHTING);
    renderObject(object, i);
    glPopMatrix();
  }
  glClear(GL_DEPTH_BUFFER_BIT);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity();
  glOrtho(0, w, 0, h, -100, 100);
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity();
  glTranslated(w - 53, 48, 0);
  glRotated(-app.pitch, 1, 0, 0);
  glRotated(app.yaw, 0, 0, 1);
  glLineWidth(2);
  glBegin(GL_LINES);
  glColor3f(.9f, .42f, .43f);
  glVertex3d(0, 0, 0);
  glVertex3d(29, 0, 0);
  glColor3f(.42f, .86f, .67f);
  glVertex3d(0, 0, 0);
  glVertex3d(0, 29, 0);
  glColor3f(.50f, .63f, 1);
  glVertex3d(0, 0, 0);
  glVertex3d(0, 0, 29);
  glEnd();
  SwapBuffers(glDC);
}
double segmentDistance(double px, double py, const Projected &a, const Projected &b, double &depth) {
  double dx = b.x - a.x, dy = b.y - a.y, den = dx * dx + dy * dy,
         t = den ? std::clamp(((px - a.x) * dx + (py - a.y) * dy) / den, 0., 1.) : 0;
  depth = a.z + t * (b.z - a.z);
  return std::hypot(px - a.x - t * dx, py - a.y - t * dy);
}
void selectSimplex(const Simplex &s, bool extend) {
  if (!extend)
    space().selection.clear();
  if (!s.empty()) {
    auto it = std::find(space().selection.begin(), space().selection.end(), s);
    if (it == space().selection.end())
      space().selection.push_back(s);
    else
      space().selection.erase(it);
  }
  redraw();
}
struct PickHit {
  int object = -1;
  Simplex simplex;
  double depth = 2, distance = 1e9;
};
PickHit hitAt(int x, int y, int dimension) {
  PickHit best;
  for (std::size_t index = 0; index < app.spaces.size() && index < projectedObjects.size(); ++index) {
    const auto &object = app.spaces[index];
    const auto &projected = projectedObjects[index];
    for (int dim = dimension < 0 ? 0 : dimension; dim <= (dimension < 0 ? 2 : dimension); ++dim)
      for (const auto &s : object.k.inDimension(dim)) {
        bool missing = false;
        for (int v : s)
          if (!projected.count(v))
            missing = true;
        if (missing)
          continue;
        double depth = 2, distance = 1e9;
        if (s.size() == 1) {
          auto p = projected.at(s[0]);
          distance = std::hypot(p.x - x, p.y - y);
          depth = p.z;
          if (distance > 13)
            continue;
        } else if (s.size() == 2) {
          distance = segmentDistance(x, y, projected.at(s[0]), projected.at(s[1]), depth);
          if (distance > 9)
            continue;
        } else {
          auto a = projected.at(s[0]), b = projected.at(s[1]), c = projected.at(s[2]);
          double den = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
          if (std::abs(den) < 1e-8)
            continue;
          double u = ((b.y - c.y) * (x - c.x) + (c.x - b.x) * (y - c.y)) / den,
                 v = ((c.y - a.y) * (x - c.x) + (a.x - c.x) * (y - c.y)) / den, t = 1 - u - v;
          if (u < 0 || v < 0 || t < 0)
            continue;
          depth = u * a.z + v * b.z + t * c.z;
          distance = 0;
        }
        if (depth < best.depth - .0004 || (std::abs(depth - best.depth) < .0004 && distance < best.distance))
          best = {static_cast<int>(index), s, depth, distance};
      }
  }
  return best;
}
void pick(int x, int y) {
  auto hit = hitAt(x, y, app.moveObjects ? -1 : app.pickDimension);
  if (hit.object < 0)
    return;
  activate(hit.object);
  if (!app.moveObjects)
    selectSimplex(hit.simplex, app.multiSelect || (GetKeyState(VK_CONTROL) & 0x8000));
}
LRESULT CALLBACK glProc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
  switch (msg) {
  case WM_CREATE: {
    glDC = GetDC(hwnd);
    PIXELFORMATDESCRIPTOR descriptor{};
    descriptor.nSize = sizeof(descriptor);
    descriptor.nVersion = 1;
    descriptor.dwFlags = PFD_DRAW_TO_WINDOW | PFD_SUPPORT_OPENGL | PFD_DOUBLEBUFFER;
    descriptor.iPixelType = PFD_TYPE_RGBA;
    descriptor.cColorBits = 32;
    descriptor.cDepthBits = 24;
    descriptor.cAlphaBits = 8;
    descriptor.iLayerType = PFD_MAIN_PLANE;
    int format = ChoosePixelFormat(glDC, &descriptor);
    if (!format || !SetPixelFormat(glDC, format, &descriptor))
      return -1;
    glRC = wglCreateContext(glDC);
    if (!glRC || !wglMakeCurrent(glDC, glRC))
      return -1;
    auto vendor = reinterpret_cast<const char *>(glGetString(GL_RENDERER));
    rendererName = vendor ? wide(vendor) : L"OpenGL";
    HFONT font = CreateFontW(-15, 0, 0, 0, FW_MEDIUM, FALSE, FALSE, FALSE, ANSI_CHARSET, OUT_TT_PRECIS,
                             CLIP_DEFAULT_PRECIS, ANTIALIASED_QUALITY, FF_DONTCARE, L"Consolas");
    auto old = SelectObject(glDC, font);
    fontLists = glGenLists(128);
    wglUseFontBitmapsW(glDC, 0, 128, fontLists);
    SelectObject(glDC, old);
    DeleteObject(font);
    return 0;
  }
  case WM_PAINT: {
    PAINTSTRUCT ps;
    BeginPaint(hwnd, &ps);
    renderGL();
    EndPaint(hwnd, &ps);
    return 0;
  }
  case WM_ERASEBKGND:
    return 1;
  case WM_SIZE:
    InvalidateRect(hwnd, nullptr, FALSE);
    return 0;
  case WM_LBUTTONDOWN:
  case WM_RBUTTONDOWN:
    SetFocus(window);
    SetCapture(hwnd);
    app.dragging = true;
    app.panning = msg == WM_RBUTTONDOWN;
    app.moved = false;
    app.movingObject = -1;
    app.moveRecorded = false;
    app.dragStart = app.lastMouse = {GET_X_LPARAM(lp), GET_Y_LPARAM(lp)};
    if (msg == WM_LBUTTONDOWN && app.moveObjects && !(GetKeyState(VK_MENU) & 0x8000)) {
      auto hit = hitAt(app.dragStart.x, app.dragStart.y, -1);
      if (hit.object >= 0) {
        activate(hit.object);
        if (auto p = floorPoint(app.dragStart.x, app.dragStart.y)) {
          app.movingObject = hit.object;
          app.moveOrigin = space().offset;
          app.floorStart = *p;
        }
      }
    }
    return 0;
  case WM_MOUSEMOVE:
    if (app.dragging) {
      int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp), dx = x - app.lastMouse.x, dy = y - app.lastMouse.y;
      if (std::abs(x - app.dragStart.x) + std::abs(y - app.dragStart.y) > 4)
        app.moved = true;
      if (app.moved) {
        if (app.movingObject >= 0) {
          if (auto p = floorPoint(x, y)) {
            if (!app.moveRecorded) {
              remember();
              app.moveRecorded = true;
            }
            auto &object = app.spaces.at(app.movingObject);
            object.offset.x = app.moveOrigin.x + p->x - app.floorStart.x;
            object.offset.y = app.moveOrigin.y + p->y - app.floorStart.y;
          }
        } else if (app.panning) {
          app.panX += dx * app.distance / 900;
          app.panY -= dy * app.distance / 900;
        } else {
          app.yaw += dx * .5;
          app.pitch = std::clamp(app.pitch + dy * .5, -89., 89.);
        }
        InvalidateRect(hwnd, nullptr, FALSE);
      }
      app.lastMouse = {x, y};
    }
    return 0;
  case WM_LBUTTONUP:
  case WM_RBUTTONUP:
    if (app.dragging) {
      if (!app.moved && msg == WM_LBUTTONUP)
        pick(GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
      app.dragging = false;
      app.movingObject = -1;
      ReleaseCapture();
    }
    return 0;
  case WM_CAPTURECHANGED:
    app.dragging = false;
    app.movingObject = -1;
    return 0;
  case WM_LBUTTONDBLCLK:
    app.yaw = -24;
    app.pitch = 56;
    fitScene();
    redraw();
    return 0;
  case WM_MOUSEWHEEL:
    app.distance = std::clamp(app.distance * std::pow(.88, GET_WHEEL_DELTA_WPARAM(wp) / 120.), 2.3, 120.);
    InvalidateRect(hwnd, nullptr, FALSE);
    return 0;
  case WM_DESTROY:
    if (glRC) {
      wglMakeCurrent(glDC, glRC);
      if (fontLists)
        glDeleteLists(fontLists, 128);
      wglMakeCurrent(nullptr, nullptr);
      wglDeleteContext(glRC);
      glRC = nullptr;
    }
    if (glDC) {
      ReleaseDC(hwnd, glDC);
      glDC = nullptr;
    }
    return 0;
  }
  return DefWindowProcW(hwnd, msg, wp, lp);
}
void perform(int action);
std::size_t selectionCount();
void drawInterface(Graphics &g) {
  hits.clear();
  g.SetSmoothingMode(SmoothingModeAntiAlias);
  g.SetTextRenderingHint(TextRenderingHintClearTypeGridFit);
  g.Clear(bg);
  const float right = static_cast<float>(width - 304), center = 246, centerW = right - center - 16;
  PointF mark[] = {{24, 47}, {41, 17}, {58, 47}, {24, 47}, {49, 32}};
  Pen logo(accent, 2.4f);
  g.DrawLines(&logo, mark, 5);
  text(g, L"SIMPLICIAL", 72, 16, 155, 27, 20, ink, true);
  text(g, L"S T U D I O", 74, 43, 150, 20, 10, muted);
  text(g, L"Лаборатория вычислительной топологии", 270, 29, 400, 26, 14, muted);
  button(g, {static_cast<float>(width - 574), 23, 72, 32}, L"↶", AUndo, false, !app.undo.empty(), 19);
  button(g, {static_cast<float>(width - 494), 23, 46, 32}, L"↷", ARedo, false, !app.redo.empty(), 19);
  button(g, {static_cast<float>(width - 438), 23, 113, 32}, L"Открыть", AOpen);
  button(g, {static_cast<float>(width - 315), 23, 123, 32}, L"Сохранить", ASave);
  button(g, {static_cast<float>(width - 182), 23, 158, 32}, L"Как пользоваться", AHelp);
  rule(g, 20, 76, static_cast<float>(width - 40));
  box(g, {16, 92, 214, static_cast<float>(height - 138)}, panel, 12);
  text(g, L"ПЕРЕТАЩИТЕ НА ПЛОСКОСТЬ", 30, 107, 190, 24, 10, muted, true);
  for (std::size_t i = 0; i < presets.size(); ++i) {
    float y = 136 + static_cast<float>(i) * 27;
    bool active = space().activePreset == static_cast<int>(i);
    RectF r(26, y, 194, 26);
    if (active)
      box(g, r, Color(255, 28, 58, 58), 6);
    text(g, presets[i].symbol, 35, y + 4, 35, 22, 12, active ? accent : muted, true);
    text(g, presets[i].name, 74, y + 4, 143, 23, 12, active ? accent : ink, active);
    hits.push_back({r, APreset + static_cast<int>(i), {}});
  }
  text(g, space().activePreset >= 0 ? presets[space().activePreset].parameterName : L"Параметр шаблона", 30,
       447, 185, 20, 11, muted);
  button(g, {28, 471, 35, 29}, L"−", AMinus);
  button(g, {69, 471, 107, 29}, number(space().parameter), AParameter);
  button(g, {182, 471, 35, 29}, L"+", APlus);
  rule(g, 29, 514, 188);
  text(g, L"ПОСТРОЕНИЯ", 30, 528, 185, 22, 11, muted, true);
  const std::vector<std::pair<std::wstring, int>> operations = {
      {L"Конус", ACone},
      {L"Надстройка", ASuspension},
      {L"Произведение", AProduct},
      {L"Джойн", AJoin},
      {L"Букет", AWedge},
      {L"Связная сумма", ASum},
      {L"Объединение", AUnion},
      {L"Фактор K/A", AQuotient},
      {L"Подразбить…", ASubdivisionMenu},
      {L"Остов", ASkeleton},
      {L"1 коллапс", ACollapse},
      {app.reduction ? L"Отменить" : L"Упростить", app.reduction ? ACancel : ASimplify}};
  for (std::size_t i = 0; i < operations.size(); ++i) {
    float x = i % 2 ? 124.f : 28.f, y = 558 + static_cast<float>(i / 2) * 34;
    button(g, {x, y, 93, 29}, operations[i].first, operations[i].second, false, true, 11);
  }
  float operandY = std::max(770.f, static_cast<float>(height - 147));
  text(g, L"СЦЕНА · " + number(app.spaces.size()) + L" ПРОСТРАНСТВ", 30, operandY - 12, 185, 20, 10, muted,
       true);
  button(g, {28, operandY + 13, 189, 29}, L"Пространства сцены…", AObjects, false, true, 11);
  button(g, {28, operandY + 48, 90, 29}, L"Копия", ACloneObject, false, true, 11);
  button(g, {125, operandY + 48, 92, 29}, L"Удалить", ARemoveObject, false, true, 11);
  box(g, {center, 92, centerW, static_cast<float>(height - 363)}, panel, 12);
  text(g, L"Сцена пространств", center + 20, 107, centerW - 205, 34, 23, ink, true);
  text(g,
       L"№" + number(app.active + 1) + L" · " + space().title + L"   ·   dim K = " +
           std::to_wstring(space().k.dimension()) + L"    ·    " + number(space().k.cells.size()) +
           L" симплексов",
       center + 20, 145, centerW - 35, 23, 12, muted);
  text(g, L"OPENGL  /  3D", right - 170, 118, 145, 23, 11, accent, true);
  std::size_t page = app.active / 4 * 4;
  float tabX = center + 16;
  for (std::size_t i = page; i < app.spaces.size() && i < page + 4; ++i) {
    float tabW = std::min(151.f, (centerW - 100) / 4);
    button(g, {tabX, 177, tabW, 25}, number(i + 1) + L" · " + app.spaces[i].title,
           AObject + static_cast<int>(i), i == app.active, true, 11);
    tabX += tabW + 5;
  }
  button(g, {right - 94, 177, 62, 25}, L"Все…", AObjects, false, true, 11);
  button(g, {center + 16, 211, 79, 28}, L"Объекты", AMoveObjects, app.moveObjects, true, 11);
  button(g, {center + 101, 211, 78, 28}, L"Вершины", APickVertex, !app.moveObjects && app.pickDimension == 0,
         true, 11);
  button(g, {center + 185, 211, 58, 28}, L"Рёбра", APickEdge, !app.moveObjects && app.pickDimension == 1,
         true, 11);
  button(g, {center + 249, 211, 58, 28}, L"Грани", APickFace, !app.moveObjects && app.pickDimension == 2,
         true, 11);
  button(g, {center + 313, 211, 61, 28}, L"Метки", ALabels, app.labels, true, 11);
  button(g, {center + 380, 211, 67, 28}, L"Заливка", AFaces, app.faces, true, 11);
  button(g, {center + 453, 211, 65, 28}, L"Прозр.", ATransparent, app.transparent, true, 11);
  button(g, {right - 102, 211, 69, 28}, L"Вписать", AResetCamera, false, true, 11);
  float viewBottom = static_cast<float>(height - 316);
  text(g,
       app.moveObjects ? L"ЛКМ: перемещение объекта    Alt+ЛКМ: вращение    ПКМ: камера    Колесо: масштаб"
                       : L"ЛКМ: выбор симплекса / вращение    ПКМ: камера    Колесо: масштаб",
       center + 18, viewBottom + 8, centerW - 30, 20, 11, muted);
  text(g,
       space().k.dimension() > 3 ? L"Показана 3D-проекция 2-остова; возможны пересечения."
                                 : L"Геометрическая реализация в ℝ³; проекции могут пересекаться.",
       center + 18, viewBottom + 29, centerW - 30, 21, 10, muted);
  box(g, {right, 92, 288, static_cast<float>(height - 138)}, panel, 12);
  text(g, L"ИНВАРИАНТЫ · №" + number(app.active + 1), right + 17, 108, 250, 23, 11, muted, true);
  button(g, {right + 17, 139, 112, 30}, app.prime ? L"Поле F" + number(app.prime) : L"Кольцо ℤ", ACoeff, true,
         true, 12);
  button(g, {right + 137, 139, 133, 30}, space().relative ? L"Пара H(K,A)" : L"Группы H(K)", ARelative,
         space().relative, true, 12);
  text(g, L"k", right + 20, 187, 25, 24, 12, muted);
  text(g, L"Hₖ", right + 62, 184, 80, 26, 16, accent, true);
  text(g, L"Hᵏ", right + 169, 184, 80, 26, 16, Color(255, 188, 167, 245), true);
  rule(g, right + 17, 214, 253);
  int totalGroups = app.result ? static_cast<int>(app.result->homology.size()) : 3;
  int groupRows = std::max(3, std::min({10, (height - 565) / 29, totalGroups}));
  float groupsBottom = 222 + groupRows * 29.f;
  if (app.result) {
    const auto &result = *app.result;
    if (result.homology.empty())
      text(g, L"Пустой комплекс: все группы 0", right + 17, 228, 254, 45, 12, muted);
    for (int row = 0; row < groupRows; ++row) {
      int d = row + app.groupScroll;
      if (d >= static_cast<int>(result.homology.size()))
        break;
      float y = 222 + row * 29.f;
      if (row % 2 == 0)
        box(g, {right + 12, y - 2, 263, 27}, Color(255, 23, 31, 43), 4);
      text(g, number(d), right + 20, y + 2, 30, 22, 12, muted);
      text(g, groupText(result.homology[d], app.prime), right + 62, y + 1, 107, 24, 14, ink,
           result.homology[d].freeRank > 0 || !result.homology[d].torsion.empty());
      text(g, groupText(result.cohomology[d], app.prime), right + 169, y + 1, 104, 24, 14, ink,
           result.cohomology[d].freeRank > 0 || !result.cohomology[d].torsion.empty());
    }
    text(g,
         L"χ = " + std::to_wstring(result.euler) + L"   ·   " +
             std::to_wstring(static_cast<int>(result.milliseconds)) + L" мс",
         right + 19, groupsBottom + 7, 255, 24, 12, accent);
    text(g, L"Выше dim K группы равны 0. Прокрутка — колесом.", right + 19, groupsBottom + 30, 255, 30, 10,
         muted, false, true);
  } else if (app.job && !app.job->done.load()) {
    text(g, L"Вычисление граничных матриц…", right + 18, 234, 250, 42, 13, accent, false, true);
    button(g, {right + 18, 285, 120, 28}, L"Отменить", ACancel, false, true, 12);
  } else
    text(g, L"Расчёт недоступен. Причина — в строке состояния.", right + 18, 234, 250, 80, 12, gold, false,
         true);
  float inspectorY = std::max(groupsBottom + 74, static_cast<float>(height - 379));
  if (app.result && inspectorY - groupsBottom > 190) {
    text(g, L"ЦЕПНОЙ КОМПЛЕКС", right + 18, groupsBottom + 83, 250, 22, 10, muted, true);
    text(g, L"k       rank Cₖ       rank ∂ₖ", right + 20, groupsBottom + 108, 250, 22, 11, muted);
    for (std::size_t d = 0; d < app.result->chainRanks.size(); ++d) {
      float y = groupsBottom + 135 + static_cast<float>(d) * 24;
      if (y + 22 > inspectorY - 25)
        break;
      text(g, number(d), right + 20, y, 30, 22, 12, muted);
      text(g, number(app.result->chainRanks[d]), right + 81, y, 65, 22, 12, ink);
      text(g, number(app.result->boundaryRanks[d]), right + 177, y, 65, 22, 12, ink);
    }
  }
  rule(g, right + 17, inspectorY - 13, 253);
  text(g, L"ВЫБРАННЫЙ СИМПЛЕКС", right + 18, inspectorY, 250, 24, 11, muted, true);
  if (space().selection.empty())
    text(g, L"Нажмите на вершину, ребро или грань. Симплексы любой размерности доступны внизу.", right + 18,
         inspectorY + 31, 251, 71, 12, muted, false, true);
  else {
    text(g, wide(topo::simplexText(space().selection.back())), right + 18, inspectorY + 30, 250, 40, 18, gold,
         true);
    text(g,
         L"dim σ = " + number(space().selection.back().size() - 1) + L"    ·    выбрано: " +
             number(space().selection.size()),
         right + 18, inspectorY + 69, 250, 23, 12, muted);
    text(g, L"∂σ = " + wide(topo::boundaryText(space().selection.back())), right + 18, inspectorY + 99, 251,
         65, 12, ink, false, true);
  }
  text(g, L"Подкомплекс A: " + number(space().a.cells.size()) + L" симплексов", right + 18, inspectorY + 173,
       253, 23, 12, Color(255, 188, 167, 245));
  button(g, {right + 17, inspectorY + 201, 144, 28}, L"A ← выделение", AMarkA, false, true, 11);
  button(g, {right + 169, inspectorY + 201, 101, 28}, L"Очистить A", AClearA, false, true, 11);
  button(g, {right + 17, inspectorY + 238, 253, 28}, L"Экспортировать группы", AExportResults, false,
         app.result.has_value(), 12);
  float bottom = static_cast<float>(height - 258);
  box(g, {center, bottom, centerW, 212}, panel, 12);
  text(g, L"КОМПЛЕКС · №" + number(app.active + 1), center + 17, bottom + 15, 155, 24, 10, muted, true);
  button(g, {center + 173, bottom + 10, 104, 26},
         app.listDimension < 0 ? L"dim: все" : L"dim: " + number(app.listDimension), AListDimension, false,
         true, 11);
  button(g, {center + 285, bottom + 10, 106, 26}, L"Мультивыбор", AMultiSelect, app.multiSelect, true, 11);
  button(g, {right - 233, bottom + 10, 100, 26}, app.allCells ? L"Все грани" : L"Максимальные", AAllCells,
         app.allCells, true, 10);
  button(g, {right - 125, bottom + 10, 92, 26}, L"Редактор", AEdit, false, true, 11);
  text(g,
       app.allCells ? L"K = { σ }    ·    выбор в сцене: " + number(selectionCount()) +
                          L"   ·   нажатие добавляет / исключает симплекс"
                    : L"K = ⟨ σ₁, …, σₘ ⟩    ·    выбор в сцене: " + number(selectionCount()) +
                          L"   ·   грани включены автоматически",
       center + 17, bottom + 45, centerW - 30, 22, 11, muted);
  auto cells = app.allCells ? std::vector<Simplex>(space().k.cells.begin(), space().k.cells.end())
                            : space().k.facets();
  if (app.listDimension >= 0)
    cells.erase(
        std::remove_if(cells.begin(), cells.end(),
                       [](const Simplex &s) { return static_cast<int>(s.size()) != app.listDimension + 1; }),
        cells.end());
  app.simplexScroll = std::clamp(app.simplexScroll, 0, std::max(0, static_cast<int>(cells.size()) - 1));
  float x = center + 17, y = bottom + 77;
  int shown = 0;
  for (std::size_t i = app.simplexScroll; i < cells.size(); ++i) {
    auto s = wide(topo::simplexText(cells[i]));
    float w = std::min(centerW - 34, std::max(56.f, static_cast<float>(s.size()) * 7.f + 20));
    if (x + w > right - 32) {
      x = center + 17;
      y += 33;
    }
    if (y + 29 > bottom + 166)
      break;
    bool selected =
        std::find(space().selection.begin(), space().selection.end(), cells[i]) != space().selection.end();
    box(g, {x, y, w, 27},
        selected ? Color(255, 70, 54, 34) : (space().a.contains(cells[i]) ? Color(255, 49, 39, 69) : raised),
        6);
    text(g, s, x + 10, y + 5, w - 15, 23, 11,
         selected ? gold : (space().a.contains(cells[i]) ? Color(255, 202, 178, 255) : ink));
    hits.push_back({{x, y, w, 27}, ASelect, cells[i]});
    x += w + 7;
    ++shown;
  }
  if (cells.empty())
    text(g, L"∅ — добавьте симплекс через редактор", center + 18, bottom + 87, centerW - 40, 25, 13, muted);
  button(g, {center + 17, bottom + 174, 112, 25}, L"Склеить…", AGlue, true, true, 11);
  button(g, {center + 136, bottom + 174, 125, 25},
         app.reverseGlue ? L"Порядок: обратный" : L"Порядок: прямой", AReverseGlue, app.reverseGlue, true,
         10);
  button(g, {center + 268, bottom + 174, 66, 25}, L"Снять", AClearSelection, false, true, 11);
  button(g, {center + 341, bottom + 174, 100, 25}, L"+ Симплекс", AAdd, false, true, 11);
  button(g, {center + 448, bottom + 174, 130, 25}, L"Удалить симплексы", ADelete, false,
         !space().selection.empty(), 10);
  text(g, number(app.simplexScroll + shown) + L" / " + number(cells.size()), center + 589, bottom + 180,
       centerW - 608, 24, 10, muted);
  SolidBrush dot(app.error ? Color(255, 250, 114, 124) : accent);
  g.FillEllipse(&dot, 20.f, static_cast<float>(height - 27), 6.f, 6.f);
  text(g, app.message, 34, static_cast<float>(height - 33), static_cast<float>(width - 340), 28, 11,
       app.error ? Color(255, 250, 141, 148) : muted);
  text(g, L"C++17  ·  OpenGL  ·  точная арифметика", static_cast<float>(width - 295),
       static_cast<float>(height - 33), 275, 28, 10, muted);
}
void resizeGL() {
  viewRect = {262, 252, static_cast<float>(width - 598), static_cast<float>(height - 568)};
  if (glWindow)
    MoveWindow(glWindow, static_cast<int>(viewRect.X), static_cast<int>(viewRect.Y),
               std::max(1, static_cast<int>(viewRect.Width)), std::max(1, static_cast<int>(viewRect.Height)),
               TRUE);
}
int integerInput(const std::wstring &value) {
  std::wistringstream in(value);
  int n;
  std::wstring extra;
  if (!(in >> n) || (in >> extra))
    throw std::runtime_error("Enter one integer");
  return n;
}
std::string sceneText() {
  std::ostringstream out;
  out << "SIMPLICIAL_SCENE 2\n" << app.spaces.size() << " " << app.active << "\n";
  for (const auto &object : app.spaces) {
    out << std::quoted(utf8(object.title)) << " " << std::setprecision(17) << object.offset.x << " "
        << object.offset.y << " " << object.offset.z << " " << object.activePreset << " " << object.parameter
        << " " << object.relative << "\n";
    out << std::quoted(topo::serialize(object.k)) << "\n" << std::quoted(topo::serialize(object.a)) << "\n";
    out << object.selection.size() << "\n";
    for (const auto &s : object.selection) {
      out << s.size();
      for (int v : s)
        out << " " << v;
      out << "\n";
    }
  }
  auto result = out.str();
  if (result.size() > 32000000)
    throw std::runtime_error("Scene exceeds 32 MB; save individual complexes instead");
  return result;
}
void loadScene(const std::string &value) {
  std::istringstream in(value);
  std::string magic;
  int version;
  std::size_t count, active;
  if (!(in >> magic >> version >> count >> active) || magic != "SIMPLICIAL_SCENE" || version != 2 ||
      count < 1 || count > 24 || active >= count)
    throw std::runtime_error("Invalid scene header");
  std::vector<Space> objects;
  for (std::size_t i = 0; i < count; ++i) {
    Space object;
    std::string title, k, a;
    if (!(in >> std::quoted(title) >> object.offset.x >> object.offset.y >> object.offset.z >>
          object.activePreset >> object.parameter >> object.relative >> std::quoted(k) >> std::quoted(a)))
      throw std::runtime_error("Invalid scene object");
    if (!std::isfinite(object.offset.x) || !std::isfinite(object.offset.y) ||
        !std::isfinite(object.offset.z) || std::abs(object.offset.x) > 100 ||
        std::abs(object.offset.y) > 100 || object.activePreset < -1 ||
        object.activePreset >= static_cast<int>(presets.size()))
      throw std::runtime_error("Invalid scene coordinates or preset");
    object.k = topo::parse(k);
    object.a = topo::parse(a);
    for (const auto &s : object.a.cells)
      if (!object.k.contains(s))
        throw std::runtime_error("A is not a subcomplex");
    object.title = wide(title);
    object.id = app.nextId++;
    std::size_t selected;
    if (!(in >> selected) || selected > object.k.cells.size())
      throw std::runtime_error("Invalid selection count");
    std::set<Simplex, topo::SimplexLess> uniqueSelection;
    for (std::size_t j = 0; j < selected; ++j) {
      std::size_t n;
      if (!(in >> n) || n < 1 || n > static_cast<std::size_t>(object.k.dimension() + 1))
        throw std::runtime_error("Invalid selected simplex");
      Simplex s(n);
      for (int &v : s)
        if (!(in >> v))
          throw std::runtime_error("Invalid vertex");
      if (!object.k.contains(s))
        throw std::runtime_error("Selection is not in the complex");
      if (!uniqueSelection.insert(s).second)
        throw std::runtime_error("Duplicate selected simplex");
      object.selection.push_back(std::move(s));
    }
    objects.push_back(std::move(object));
  }
  std::string extra;
  if (in >> extra)
    throw std::runtime_error("Unexpected data after scene");
  remember();
  if (app.reduction) {
    app.reduction->cancel = true;
    app.reduction.reset();
  }
  app.spaces = std::move(objects);
  for (std::size_t i = 0; i < count; ++i) {
    app.active = i;
    layoutVertices();
  }
  app.active = active;
  app.simplexScroll = 0;
  fitScene();
  calculate();
  redraw();
}
std::size_t selectionCount() {
  std::size_t count = 0;
  for (const auto &object : app.spaces)
    count += object.selection.size();
  return count;
}
void clearSelection() {
  for (auto &object : app.spaces)
    object.selection.clear();
  redraw();
}
void chooseObject() {
  HMENU menu = CreatePopupMenu();
  for (std::size_t i = 0; i < app.spaces.size(); ++i) {
    auto label = number(i + 1) + L". " + app.spaces[i].title + L"    [" +
                 number(app.spaces[i].selection.size()) + L" выбрано]";
    AppendMenuW(menu, MF_STRING | (i == app.active ? MF_CHECKED : 0), i + 1, label.c_str());
  }
  POINT p;
  GetCursorPos(&p);
  int selected = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, p.x, p.y, 0, window, nullptr);
  DestroyMenu(menu);
  if (selected)
    activate(selected - 1);
}
void binaryOperation(int action) {
  std::wstring title = action == AProduct ? L"Произведение"
                       : action == AJoin  ? L"Джойн"
                       : action == AWedge ? L"Букет"
                       : action == ASum   ? L"Связная сумма"
                                          : L"Объединение";
  auto selected = operands(title);
  if (!selected)
    return;
  const auto &a = app.spaces.at(selected->first);
  const auto &b = app.spaces.at(selected->second);
  Complex result;
  auto vertex = [](const Space &s) {
    for (const auto &f : s.selection)
      if (f.size() == 1)
        return f[0];
    return -1;
  };
  auto facet = [](const Space &s) {
    for (const auto &f : s.selection)
      if (static_cast<int>(f.size()) == s.k.dimension() + 1)
        return f;
    return Simplex{};
  };
  if (action == AProduct)
    result = topo::product(a.k, b.k);
  else if (action == AJoin)
    result = topo::join(a.k, b.k);
  else if (action == AWedge)
    result = topo::wedge(a.k, b.k, vertex(a), vertex(b));
  else if (action == ASum)
    result = topo::connectedSum(a.k, b.k, facet(a), facet(b));
  else
    result = topo::disjointUnion(a.k, b.k);
  std::wstring name =
      title + L" [" + number(selected->first + 1) + L", " + number(selected->second + 1) + L"]";
  if (selected->retain)
    addSpace(std::move(result), name);
  else {
    remember();
    for (int i = static_cast<int>(app.spaces.size()) - 1; i >= 0; --i)
      if (i == selected->first || i == selected->second)
        app.spaces.erase(app.spaces.begin() + i);
    addSpace(std::move(result), name, std::nullopt, false);
  }
  message(L"Построено: " + name + L". Результат — отдельное пространство сцены.");
}
void glueSelection() {
  if (selectionCount() < 2)
    throw std::runtime_error("Выберите хотя бы два симплекса в нижней панели. Выделение сохраняется при "
                             "переключении пространств.");
  Complex combined;
  std::vector<Simplex> chosen;
  std::vector<std::size_t> sources;
  Vec3 center;
  int next = 0;
  std::size_t dimension = 0;
  for (std::size_t i = 0; i < app.spaces.size(); ++i) {
    const auto &object = app.spaces[i];
    if (object.selection.empty())
      continue;
    sources.push_back(i);
    std::map<int, int> map;
    for (int v : object.k.vertices()) {
      int id = next++;
      map[v] = id;
      auto p = object.layout.at(v);
      combined.positions[id] = {p.x + object.offset.x, p.y + object.offset.y, p.z + object.offset.z};
    }
    for (const auto &f : object.k.facets()) {
      Simplex s;
      for (int v : f)
        s.push_back(map.at(v));
      combined.add(s);
    }
    for (const auto &f : object.selection) {
      if (dimension && dimension != f.size())
        throw std::runtime_error("Для склейки выберите симплексы одинаковой размерности. Можно выбирать "
                                 "симплексы любой размерности, в том числе из разных пространств.");
      dimension = f.size();
      Simplex s;
      for (int v : f)
        s.push_back(map.at(v));
      chosen.push_back(std::move(s));
    }
    center.x += object.offset.x;
    center.y += object.offset.y;
  }
  auto result = topo::glue(combined, chosen, app.reverseGlue);
  center.x /= sources.size();
  center.y /= sources.size();
  remember();
  for (auto it = sources.rbegin(); it != sources.rend(); ++it)
    app.spaces.erase(app.spaces.begin() + *it);
  addSpace(std::move(result.complex), L"Склейка " + number(chosen.size()) + L" симплексов", center, false);
  fitScene();
  message(L"Склейка выполнена. Треугольников разделено на 3: " + number(result.triangleSplits) +
          L"; всего подразделений: " + number(result.subdivisions) +
          (result.refinedDomain ? L". Пересекающиеся грани согласованы после подразделения." : L".") +
          L" Ctrl+Z отменяет склейку.");
}
void gluingMenu() {
  HMENU menu = CreatePopupMenu();
  AppendMenuW(menu, MF_STRING | (selectionCount() < 2 ? MF_GRAYED : 0), 1,
              L"Все выбранные симплексы — в один");
  AppendMenuW(menu, MF_STRING, 2, L"Независимые пары граней: задать соответствия…");
  AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
  AppendMenuW(menu, MF_STRING, 3, L"Из активного диска → тор T²   (a b -a -b)");
  AppendMenuW(menu, MF_STRING, 4, L"Из активного диска → RP²   (a a)");
  AppendMenuW(menu, MF_STRING, 5, L"Из активного диска → бутылка Клейна   (a b -a b)");
  AppendMenuW(menu, MF_STRING, 6, L"Из активного диска → сфера S²   (a -a)");
  AppendMenuW(menu, MF_STRING, 7, L"Своё слово склейки сторон диска…");
  AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
  AppendMenuW(menu, MF_STRING, 8, L"Добавить куб: трёхмерная фундаментальная область");
  AppendMenuW(menu, MF_STRING, 9, L"Из активного куба → трёхмерный тор T³");
  AppendMenuW(menu, MF_STRING, 10, L"Из активного куба → RP³ (антиподальные грани)");
  AppendMenuW(menu, MF_STRING, 11, L"Из активного куба → полноторий D² × S¹");
  POINT p;
  GetCursorPos(&p);
  int choice = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, p.x, p.y, 0, window, nullptr);
  DestroyMenu(menu);
  if (!choice)
    return;
  if (choice == 1) {
    glueSelection();
    return;
  }
  if (choice == 8) {
    addSpace(topo::preset("cube"), L"Куб D³ · фундаментальная область");
    app.labels = true;
    message(L"Куб добавлен. «Склеить…» → T³ / RP³ / полноторий; либо задайте свои пары треугольных граней.");
    return;
  }
  std::string word, cubeKind;
  std::wstring title = L"Склейка по схеме";
  std::vector<topo::FacePairing> initial;
  if (choice >= 3 && choice <= 7) {
    word = choice == 3 ? "a b -a -b" : choice == 4 ? "a a" : choice == 5 ? "a b -a b" : "a -a";
    if (choice == 7) {
      auto input = edit(L"Слово склейки границы диска",
                        L"Стороны идут по обходу границы. Одинаковые буквы склеиваются, минус меняет направление.\n"
                        L"Каждая буква встречается дважды. Число рёбер границы кратно числу сторон слова.",
                        L"a b -a -b", true);
      if (!input)
        return;
      word = utf8(*input);
    }
    initial = topo::polygonPairings(space().k, word);
    title = choice == 3 ? L"Тор T² из диска" : choice == 4 ? L"RP² из диска"
            : choice == 5 ? L"Бутылка Клейна из диска" : choice == 6 ? L"Сфера S² из диска"
                                                                  : L"Диск / " + wide(word);
  } else if (choice >= 9) {
    cubeKind = choice == 9 ? "torus3" : choice == 10 ? "rp3" : "solidtorus";
    initial = topo::cubePairings(space().k, cubeKind);
    title = choice == 9 ? L"Тор T³ из куба" : choice == 10 ? L"RP³ из куба" : L"Полноторий из куба";
  } else {
    if (space().selection.size() % 2)
      throw std::runtime_error("Для заполнения схемы выберите чётное число граней активного комплекса или снимите выбор.");
    for (std::size_t i = 0; i + 1 < space().selection.size(); i += 2) {
      auto target = space().selection[i + 1];
      if (app.reverseGlue)
        std::reverse(target.begin(), target.end());
      initial.push_back({space().selection[i], std::move(target)});
    }
  }
  auto initialText = topo::serializePairings(initial);
  auto value = edit(title + L" · соответствия вершин",
                    L"Одна пара в строке: {0,1,2} -> {5,4,3}. Порядок задаёт соответствие вершин.\n"
                    L"Пары применяются одновременно; метки относятся к активному комплексу.\n"
                    L"Внутри пары размерности совпадают. Общие грани и любые перестановки допускаются.",
                    wide(initialText));
  if (!value)
    return;
  auto pairs = topo::parsePairings(utf8(*value));
  bool unchanged = topo::serializePairings(pairs) == initialText;
  auto result = unchanged && !word.empty() ? topo::gluePolygon(space().k, word)
                : unchanged && !cubeKind.empty() ? topo::glueCube(space().k, cubeKind)
                                                : topo::glueFaces(space().k, pairs);
  replace(std::move(result.complex), title);
  fitScene();
  message(L"Применено независимых пар: " + number(pairs.size()) + L". Подразделений: " +
          number(result.subdivisions) + L"; треугольников через центр: " + number(result.triangleSplits) +
          L". Ctrl+Z возвращает исходную область.");
}
void startReduction() {
  if (app.reduction)
    app.reduction->cancel = true;
  auto job = std::make_shared<ReductionJob>();
  job->result = space().k;
  job->result.positions = space().layout;
  job->id = space().id;
  job->revision = space().revision;
  job->before = space().k.cells.size();
  Complex protect = space().a;
  app.reduction = job;
  std::thread([job, protect = std::move(protect)] {
    try {
      job->report = topo::reduce(job->result, &protect, &job->cancel);
    } catch (const std::exception &e) {
      job->error = e.what();
    }
    job->done.store(true, std::memory_order_release);
  }).detach();
  message(L"Упрощение в фоне: коллапсы и стягивания рёбер с проверкой полного условия на линки…");
}
void finishReduction() {
  if (!app.reduction || !app.reduction->done.load(std::memory_order_acquire))
    return;
  auto job = app.reduction;
  app.reduction.reset();
  if (job->cancel) {
    message(L"Упрощение отменено; исходный комплекс сохранён.");
    return;
  }
  if (!job->error.empty()) {
    message(L"Упрощение: " + wide(job->error), true);
    return;
  }
  auto it =
      std::find_if(app.spaces.begin(), app.spaces.end(), [&](const Space &s) { return s.id == job->id; });
  if (it == app.spaces.end() || it->revision != job->revision) {
    message(L"Результат упрощения устарел: исходное пространство изменилось.");
    return;
  }
  if (job->before == job->result.cells.size()) {
    message(L"Безопасных упрощений больше нет. Это не доказывает минимальность комплекса.");
    return;
  }
  remember();
  auto active = app.active;
  app.active = static_cast<std::size_t>(it - app.spaces.begin());
  space().k = std::move(job->result);
  space().selection.clear();
  space().activePreset = -1;
  space().collapseLog = job->report.collapses;
  space().contractionLog = job->report.contractions;
  ++space().revision;
  layoutVertices();
  auto title = space().title;
  bool current = active == app.active;
  app.active = active;
  if (current) {
    app.simplexScroll = 0;
    calculate();
  }
  message(title + L": " + number(job->before) + L" → " + number(it->k.cells.size()) +
          L" симплексов; коллапсов " + number(job->report.collapses.size()) + L", стягиваний рёбер " +
          number(job->report.contractions.size()) + L". Гомотопический тип сохранён.");
}
void perform(int action) {
  try {
    if (action >= AObject) {
      activate(action - AObject);
      return;
    }
    if (action >= APreset) {
      int i = action - APreset;
      if (i >= static_cast<int>(presets.size()))
        return;
      const auto &p = presets[i];
      addSpace(topo::preset(p.key, p.parameter), p.name);
      space().activePreset = i;
      space().parameter = p.parameter;
      message(L"Открыто пространство: " + space().title);
      return;
    }
    switch (action) {
    case AUndo:
      if (!app.undo.empty()) {
        app.redo.push_back(snapshot());
        auto s = app.undo.back();
        app.undo.pop_back();
        restore(s);
        message(L"Изменение отменено.");
      }
      break;
    case ARedo:
      if (!app.redo.empty()) {
        app.undo.push_back(snapshot());
        auto s = app.redo.back();
        app.redo.pop_back();
        restore(s);
        message(L"Изменение возвращено.");
      }
      break;
    case AOpen:
      if (auto path = fileDialog(false)) {
        auto data = readFile(*path);
        if (data.rfind("SIMPLICIAL_SCENE ", 0) == 0)
          loadScene(data);
        else
          addSpace(topo::parse(data), std::filesystem::path(*path).stem().wstring());
        message(data.rfind("SIMPLICIAL_SCENE ", 0) == 0 ? L"Сцена загружена."
                                                        : L"Комплекс добавлен на сцену.");
      }
      break;
    case ASave:
      if (auto path = fileDialog(true)) {
        auto extension = std::filesystem::path(*path).extension().wstring();
        writeFile(*path,
                  extension == L".simp" || extension == L".txt" ? topo::serialize(space().k) : sceneText());
        message(L"Сохранено. Файл .sstudio содержит все пространства сцены, их положение, выделение и "
                L"подкомплексы A.");
      }
      break;
    case AHelp:
      MessageBoxW(
          window,
          L"Перетащите шаблон из библиотеки на плоскость OpenGL или нажмите на него: каждый раз добавляется "
          L"новое пространство. В режиме «Объекты» ЛКМ перемещает объект по плоскости; Alt+ЛКМ или ЛКМ на "
          L"пустом месте вращает сцену. ПКМ переносит камеру, колесо приближает.\n\n"
          L"У каждого пространства есть свой номер. Верхние вкладки и кнопка «Пространства» переключают "
          L"активный объект; нижняя панель и группы относятся к нему. Выделение сохраняется отдельно для "
          L"каждого объекта.\n\n"
          L"Нижняя панель: мультивыбор включён по умолчанию. Нажатия добавляют и исключают симплексы без "
          L"Ctrl. «dim: все» позволяет быстро выбрать размерность; доступны все непустые симплексы, включая "
          L"внутренние грани. «Снять» очищает выбор во всей сцене.\n\n"
          L"Для склейки выделите не менее двух симплексов одинаковой размерности в одном или нескольких "
          L"пространствах. «Склеить… → Все выбранные» отождествляет их вершина к вершине по возрастающему порядку меток; "
          L"«Порядок» разворачивает порядок в целевых симплексах. Пересечения и отождествления концов "
          L"поддерживаются: треугольники делятся на три через центр, грани и рёбра при необходимости "
          L"дополнительно подразделяются с сохранением соответствий. "
          L"При необходимости комплекс автоматически подразделяется, чтобы сохранить петли. Склеиваемые "
          L"объекты заменяются результатом; Ctrl+Z возвращает исходную сцену.\n\n"
          L"«Склеить…» также содержит независимые пары граней: {0,1,2} -> {5,4,3}; порядок вершин задаётся "
          L"явно. Для диска есть схемы тора, RP², бутылки Клейна и своё слово сторон. Для трёхмерных склеек "
          L"добавьте куб через то же меню и выберите T³, RP³ или полноторий. Перед применением схема "
          L"показывается в редакторе и допускает изменение.\n\n"
          L"Произведение, джойн, букет, сумма и объединение открывают окно с двумя независимыми списками "
          L"операндов. Можно сохранить исходные объекты либо заменить их результатом. Выбранные вершины / "
          L"максимальные симплексы задают места букета / суммы.\n\n"
          L"«Упростить» в фоне выполняет коллапсы и стягивания рёбер, проверяя полное условие lk(u) ∩ lk(v) "
          L"= lk(uv). Это работает и на подразделённых замкнутых поверхностях. A фиксируется. «1 коллапс» "
          L"выполняет только элементарный коллапс. Достижение минимума не гарантируется.\n\n"
          L"Формат .sstudio сохраняет всю сцену, .simp — активный комплекс. Ctrl+O/S/Z/Y — "
          L"открыть/сохранить/отмена/повтор; Esc — снять выбор; R — вписать сцену; F/T/G/L — "
          L"заливка/прозрачность/сетка/метки. Для размерности выше 3 показывается проекция 2-остова.",
          L"SimplicialStudio · сцена и склейка", MB_OK | MB_ICONINFORMATION);
      break;
    case ACoeff: {
      auto input = edit(L"Коэффициенты",
                        L"Введите Z для целых коэффициентов или простое число p ≤ 65521 для поля "
                        L"Fp.\nНапример: Z, 2, 3, 5, 101.",
                        app.prime ? number(app.prime) : L"Z", true);
      if (input) {
        std::wistringstream in(*input);
        std::wstring value, extra;
        in >> value;
        if (in >> extra)
          throw std::runtime_error("Enter Z or one prime number");
        int p = 0;
        if (value != L"Z" && value != L"z" && value != L"ℤ") {
          p = integerInput(value);
          if (!topo::isPrime(p))
            throw std::runtime_error("Coefficient must be Z or a prime from 2 to 65521");
        }
        app.prime = p;
        calculate();
        message(L"Коэффициенты изменены.");
      }
    } break;
    case ARelative:
      if (!space().relative && space().a.cells.empty())
        throw std::runtime_error("Select simplices and use A <- selection first");
      space().relative = !space().relative;
      calculate();
      redraw();
      break;
    case ALabels:
      app.labels = !app.labels;
      redraw();
      break;
    case AFaces:
      app.faces = !app.faces;
      redraw();
      break;
    case ATransparent:
      app.transparent = !app.transparent;
      redraw();
      break;
    case AGrid:
      app.grid = !app.grid;
      redraw();
      break;
    case AResetCamera:
      app.yaw = -24;
      app.pitch = 56;
      fitScene();
      redraw();
      break;
    case APickVertex:
    case APickEdge:
    case APickFace:
      app.pickDimension = action - APickVertex;
      app.moveObjects = false;
      redraw();
      break;
    case AAllCells:
      app.allCells = !app.allCells;
      app.simplexScroll = 0;
      redraw();
      break;
    case AEdit:
      if (auto value =
              edit(L"Редактор абстрактного комплекса",
                   L"Перечислите максимальные симплексы: {0,1,2}, {2,3}.\nМожно по одному на строку. Все "
                   L"грани добавляются автоматически. Пустой текст создаёт пустой комплекс.",
                   wide(topo::serialize(space().k)))) {
        replace(topo::parse(utf8(*value)), L"Свой комплекс");
        message(L"Комплекс обновлён.");
      }
      break;
    case AAdd:
      if (auto value = edit(L"Добавить симплексы",
                            L"Введите {0,1,2} или несколько симплексов. Используйте целые неотрицательные "
                            L"метки вершин.\nВсе непустые грани будут включены автоматически.",
                            L"")) {
        auto added = topo::parse(utf8(*value)), out = space().k;
        for (const auto &f : added.facets())
          out.add(f);
        auto title = space().title;
        replace(std::move(out), title);
        message(L"Симплексы добавлены.");
      }
      break;
    case ADelete:
      if (!space().selection.empty()) {
        auto out = space().k;
        for (const auto &s : space().selection)
          out.eraseStar(s);
        replace(std::move(out), L"Подкомплекс");
        message(L"Удалены выбранные симплексы и все содержащие их кограни.");
      }
      break;
    case AMarkA:
      if (space().selection.empty())
        throw std::runtime_error("Select at least one simplex");
      remember();
      space().a = topo::selectedSubcomplex(space().k, space().selection);
      ++space().revision;
      if (space().relative)
        calculate();
      message(L"Подкомплекс A выделен фиолетовым. Можно вычислить H(K,A) или построить K/A.");
      break;
    case AClearA:
      remember();
      space().a = Complex{};
      ++space().revision;
      space().relative = false;
      calculate();
      redraw();
      break;
    case ACone:
      replace(topo::cone(space().k), L"Конус C(K)");
      message(L"Добавлена вершина конуса; все симплексы соединены с ней.");
      break;
    case ASuspension:
      replace(topo::suspension(space().k), L"Надстройка ΣK");
      message(L"Построена обычная надстройка K * S⁰.");
      break;
    case ASubdivisionMenu: {
      HMENU menu = CreatePopupMenu();
      AppendMenuW(menu, MF_STRING, 1, L"Через центр: треугольник → 3 треугольника");
      AppendMenuW(menu, MF_STRING, 2, L"Барицентрически: треугольник → 6 треугольников");
      POINT p;
      GetCursorPos(&p);
      int selected = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, p.x, p.y, 0, window, nullptr);
      DestroyMenu(menu);
      if (selected)
        perform(selected == 1 ? ATriangleSplit : ASubdivision);
      break;
    }
    case ATriangleSplit: {
      std::vector<Simplex> chosen;
      for (const auto &s : space().selection)
        if (s.size() == 3)
          chosen.push_back(s);
      if (!space().selection.empty() && chosen.empty())
        throw std::runtime_error("Выберите треугольники или снимите выбор для разбиения всех треугольников.");
      auto out = topo::splitTriangles(space().k, chosen);
      auto selection = space().selection;
      replace(std::move(out), space().title + L" · центр ×3");
      // Vertices and boundary edges survive; retain any such selected simplices.
      for (const auto &s : selection)
        if (space().k.contains(s))
          space().selection.push_back(s);
      message(
          L"Каждый выбранный треугольник разделён через центр на три. Исходные вершины и рёбра сохранены.");
      break;
    }
    case ASubdivision:
      replace(topo::subdivision(space().k), space().title + L" · sd");
      message(L"Барицентрическое подразделение сохраняет гомеоморфный тип.");
      break;
    case ASimplify:
      startReduction();
      break;
    case ACollapse: {
      auto out = space().k;
      auto log = topo::simplify(out, true, &space().a);
      if (log.empty()) {
        message(L"Свободных граней нет. Элементарные коллапсы больше невозможны.");
        break;
      }
      remember();
      space().k = std::move(out);
      space().selection.clear();
      space().activePreset = -1;
      app.simplexScroll = 0;
      space().collapseLog = log;
      ++space().revision;
      layoutVertices();
      calculate();
      message(L"Коллапсов: " + number(log.size()) + L". Последняя пара: " +
              wide(topo::simplexText(log.back().face)) + L" ⊂ " + wide(topo::simplexText(log.back().coface)) +
              L". Гомотопический тип сохранён.");
    } break;
    case AProduct:
    case AJoin:
    case AWedge:
    case ASum:
    case AUnion:
      binaryOperation(action);
      break;
    case AQuotient:
      replace(topo::quotientModel(space().k, space().a), L"Фактор K/A · модель");
      message(L"Построена гомотопическая модель K/A = K ∪ₐ C(A); геометрически это конус отображения.");
      break;
    case ASkeleton:
      if (auto value = edit(L"Остов комплекса",
                            L"Введите размерность остова (целое неотрицательное число).\nОперация удаляет "
                            L"все симплексы большей размерности.",
                            L"1", true)) {
        int d = integerInput(*value);
        replace(topo::skeleton(space().k, d), number(d) + L"-остов");
        message(L"Построен остов заданной размерности.");
      }
      break;
    case AStoreB:
    case AEditB:
      chooseObject();
      break;
    case AMoveObjects:
      app.moveObjects = true;
      redraw();
      break;
    case AMultiSelect:
      app.multiSelect = !app.multiSelect;
      redraw();
      break;
    case AClearSelection:
      clearSelection();
      break;
    case AGlue:
      gluingMenu();
      break;
    case AGlueSelected:
      glueSelection();
      break;
    case AReverseGlue:
      app.reverseGlue = !app.reverseGlue;
      redraw();
      break;
    case AObjects:
      chooseObject();
      break;
    case AListDimension: {
      HMENU menu = CreatePopupMenu();
      AppendMenuW(menu, MF_STRING, 1, L"Все размерности");
      for (int d = 0; d <= space().k.dimension(); ++d) {
        auto label = L"Размерность " + number(d);
        AppendMenuW(menu, MF_STRING, d + 2, label.c_str());
      }
      POINT p;
      GetCursorPos(&p);
      int selected = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY, p.x, p.y, 0, window, nullptr);
      DestroyMenu(menu);
      if (selected) {
        app.listDimension = selected - 2;
        app.allCells = true;
        app.simplexScroll = 0;
        redraw();
      }
      break;
    }
    case ACloneObject: {
      if (app.spaces.size() >= 24)
        throw std::runtime_error("The scene supports at most 24 spaces");
      auto object = space();
      remember();
      object.id = app.nextId++;
      object.offset.x += 4.5;
      object.selection.clear();
      object.title += L" · копия";
      app.spaces.push_back(std::move(object));
      app.active = app.spaces.size() - 1;
      app.simplexScroll = 0;
      fitScene();
      calculate();
      redraw();
      break;
    }
    case ARemoveObject: {
      remember();
      if (app.spaces.size() == 1)
        replace(Complex{}, L"Пустая сцена", false);
      else {
        app.spaces.erase(app.spaces.begin() + app.active);
        app.active = std::min(app.active, app.spaces.size() - 1);
        app.simplexScroll = 0;
        fitScene();
        calculate();
        redraw();
      }
      break;
    }
    case AParameter:
    case APlus:
    case AMinus: {
      if (space().activePreset < 0)
        throw std::runtime_error("Select a template in the library first");
      const auto &p = presets[space().activePreset];
      int parameter = space().parameter;
      if (action == AParameter) {
        auto value = edit(L"Параметр шаблона",
                          std::wstring(p.parameterName) + L". Введите целое число.\nСложность растёт с "
                                                          L"размерностью; превышение лимита будет отклонено.",
                          number(parameter), true);
        if (!value)
          break;
        parameter = integerInput(*value);
      } else
        parameter += action == APlus ? 1 : -1;
      int index = space().activePreset;
      auto k = topo::preset(p.key, parameter);
      replace(std::move(k), p.name);
      space().activePreset = index;
      space().parameter = parameter;
      message(L"Шаблон перестроен.");
    } break;
    case AExportResults:
      if (app.result)
        if (auto path = fileDialog(true, L"txt")) {
          std::ostringstream s;
          s << "SimplicialStudio\n"
            << utf8(space().title) << "\n"
            << (space().relative ? "Relative (K,A)" : "Absolute K")
            << "; coefficients: " << (app.prime ? "F_" + std::to_string(app.prime) : "Z") << "\n";
          for (std::size_t d = 0; d < app.result->homology.size(); ++d)
            s << "H_" << d << " = " << app.result->homology[d].str(app.prime) << "; H^" << d << " = "
              << app.result->cohomology[d].str(app.prime) << "\n";
          s << "All higher groups are zero.\nEuler = " << app.result->euler << "\n\n"
            << topo::serialize(space().k);
          if (space().relative)
            s << "\n# Relative subcomplex A:\n" << topo::serialize(space().a);
          if (!space().collapseLog.empty()) {
            s << "\n# Elementary collapses (free face < coface):\n";
            for (const auto &c : space().collapseLog)
              s << "# " << topo::simplexText(c.face) << " < " << topo::simplexText(c.coface) << "\n";
          }
          if (!space().contractionLog.empty()) {
            s << "\n# Link-condition edge contractions (kept <- removed):\n";
            for (const auto &edge : space().contractionLog)
              s << "# " << edge.kept << " <- " << edge.removed << "\n";
          }
          writeFile(*path, s.str());
          message(L"Группы и комплекс экспортированы.");
        }
      break;
    case ACancel:
      if (app.reduction)
        app.reduction->cancel = true;
      if (app.job) {
        app.job->cancel = true;
        message(L"Вычисление отменяется…");
      }
      break;
    }
  } catch (const std::exception &e) {
    message(L"Ошибка: " + wide(e.what()), true);
    MessageBoxW(window, wide(e.what()).c_str(), L"Операция не выполнена", MB_OK | MB_ICONWARNING);
  }
  redraw();
}
LRESULT CALLBACK mainProc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
  switch (msg) {
  case WM_CREATE:
    window = hwnd;
    addSpace(topo::preset("torus", 8), L"Тор", std::nullopt, false);
    space().activePreset = 5;
    space().parameter = 8;
    glWindow =
        CreateWindowExW(0, L"SimplicialGL", L"OpenGL пространство", WS_CHILD | WS_VISIBLE | WS_CLIPSIBLINGS,
                        262, 220, 800, 400, hwnd, nullptr, instance, nullptr);
    if (!glWindow)
      return -1;
    SetTimer(hwnd, 1, 80, nullptr);
    layoutVertices();
    calculate();
    return 0;
  case WM_GETMINMAXINFO: {
    auto *info = reinterpret_cast<MINMAXINFO *>(lp);
    info->ptMinTrackSize = {1260, 980};
    return 0;
  }
  case WM_SIZE:
    width = LOWORD(lp);
    height = HIWORD(lp);
    resizeGL();
    redraw();
    return 0;
  case WM_ERASEBKGND:
    return 1;
  case WM_PAINT: {
    PAINTSTRUCT ps;
    HDC dc = BeginPaint(hwnd, &ps);
    if (width > 0 && height > 0) {
      Bitmap bitmap(width, height, PixelFormat32bppPARGB);
      Graphics g(&bitmap);
      drawInterface(g);
      Graphics target(dc);
      target.DrawImage(&bitmap, 0, 0);
    }
    EndPaint(hwnd, &ps);
    return 0;
  }
  case WM_LBUTTONDOWN: {
    int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp);
    for (const auto &hit : hits)
      if (hit.action >= APreset && hit.action < APreset + static_cast<int>(presets.size()) &&
          hit.rect.Contains(static_cast<float>(x), static_cast<float>(y))) {
        app.paletteDrag = hit.action - APreset;
        app.dragStart = {x, y};
        app.moved = false;
        SetCapture(hwnd);
        SetCursor(LoadCursorW(nullptr, IDC_CROSS));
        break;
      }
    return 0;
  }
  case WM_CAPTURECHANGED:
    app.paletteDrag = -1;
    app.dropPreview.reset();
    redraw();
    return 0;
  case WM_MOUSEMOVE: {
    int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp), next = -1;
    if (app.paletteDrag >= 0) {
      if (std::abs(x - app.dragStart.x) + std::abs(y - app.dragStart.y) > 5)
        app.moved = true;
      app.dropPreview.reset();
      if (viewRect.Contains(static_cast<float>(x), static_cast<float>(y)))
        app.dropPreview = floorPoint(x - static_cast<int>(viewRect.X), y - static_cast<int>(viewRect.Y));
      SetCursor(LoadCursorW(nullptr, app.dropPreview ? IDC_CROSS : IDC_HAND));
      redraw();
      return 0;
    }
    for (const auto &hit : hits)
      if (hit.rect.Contains(static_cast<float>(x), static_cast<float>(y)))
        next = hit.action;
    if (next != hovered) {
      hovered = next;
      InvalidateRect(hwnd, nullptr, FALSE);
    }
    SetCursor(LoadCursorW(nullptr, next >= 0 ? IDC_HAND : IDC_ARROW));
    return 0;
  }
  case WM_LBUTTONUP: {
    int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp);
    if (app.paletteDrag >= 0) {
      int index = app.paletteDrag;
      bool moved = app.moved;
      auto point = app.dropPreview;
      app.paletteDrag = -1;
      app.dropPreview.reset();
      ReleaseCapture();
      if (point) {
        try {
          const auto &p = presets.at(index);
          addSpace(topo::preset(p.key, p.parameter), p.name, *point);
          space().activePreset = index;
          space().parameter = p.parameter;
          message(L"Пространство добавлено на плоскость. В режиме «Объекты» его можно перемещать мышью.");
        } catch (const std::exception &e) {
          message(wide(e.what()), true);
        }
      } else if (!moved)
        perform(APreset + index);
      redraw();
      return 0;
    }
    for (const auto &hit : hits)
      if (hit.rect.Contains(static_cast<float>(x), static_cast<float>(y))) {
        int action = hit.action;
        auto s = hit.simplex;
        if (action == ASelect)
          selectSimplex(s, app.multiSelect || (GetKeyState(VK_CONTROL) & 0x8000));
        else
          perform(action);
        break;
      }
    return 0;
  }
  case WM_MOUSEWHEEL: {
    POINT p{GET_X_LPARAM(lp), GET_Y_LPARAM(lp)};
    ScreenToClient(hwnd, &p);
    int delta = GET_WHEEL_DELTA_WPARAM(wp) > 0 ? -1 : 1;
    if (p.x > width - 304 && p.y < height - 390) {
      int max = app.result ? static_cast<int>(app.result->homology.size()) - 1 : 0;
      app.groupScroll = std::clamp(app.groupScroll + delta, 0, std::max(0, max));
    } else if (p.y > height - 258 && p.x > 246 && p.x < width - 320)
      app.simplexScroll = std::max(0, app.simplexScroll + delta * 5);
    else if (viewRect.Contains(static_cast<float>(p.x), static_cast<float>(p.y)))
      app.distance = std::clamp(app.distance * std::pow(.88, GET_WHEEL_DELTA_WPARAM(wp) / 120.), 2.3, 120.);
    redraw();
    return 0;
  }
  case WM_KEYDOWN: {
    bool ctrl = (GetKeyState(VK_CONTROL) & 0x8000) != 0;
    if (ctrl && wp == 'Z')
      perform(AUndo);
    else if (ctrl && wp == 'Y')
      perform(ARedo);
    else if (ctrl && wp == 'S')
      perform(ASave);
    else if (ctrl && wp == 'O')
      perform(AOpen);
    else if (wp == VK_DELETE)
      perform(ADelete);
    else if (wp == VK_ESCAPE) {
      clearSelection();
      redraw();
    } else if (wp == 'R')
      perform(AResetCamera);
    else if (wp == 'F')
      perform(AFaces);
    else if (wp == 'T')
      perform(ATransparent);
    else if (wp == 'G')
      perform(AGrid);
    else if (wp == 'L')
      perform(ALabels);
    return 0;
  }
  case WM_TIMER:
    finishReduction();
    if (app.job && app.job->done.load(std::memory_order_acquire) && !app.result) {
      if (app.job->error.empty()) {
        app.result = app.job->result;
        InvalidateRect(hwnd, nullptr, FALSE);
      } else {
        auto error = app.job->error;
        app.job.reset();
        message(L"Вычисление: " + wide(error), true);
      }
    }
    return 0;
  case WM_CLOSE:
    DestroyWindow(hwnd);
    return 0;
  case WM_DESTROY:
    if (app.reduction)
      app.reduction->cancel = true;
    if (app.job)
      app.job->cancel = true;
    KillTimer(hwnd, 1);
    PostQuitMessage(0);
    return 0;
  }
  return DefWindowProcW(hwnd, msg, wp, lp);
}
} // namespace

int WINAPI wWinMain(HINSTANCE hInstance, HINSTANCE, PWSTR, int show) {
  instance = hInstance;
  SetProcessDPIAware();
  GdiplusStartupInput input;
  ULONG_PTR token;
  GdiplusStartup(&token, &input, nullptr);
  WNDCLASSEXW wc{};
  wc.cbSize = sizeof(wc);
  wc.hInstance = instance;
  wc.hCursor = LoadCursorW(nullptr, IDC_ARROW);
  wc.style = CS_HREDRAW | CS_VREDRAW;
  wc.lpfnWndProc = mainProc;
  wc.lpszClassName = L"SimplicialStudio";
  wc.hIcon = LoadIconW(nullptr, IDI_APPLICATION);
  RegisterClassExW(&wc);
  wc.style = CS_OWNDC | CS_DBLCLKS;
  wc.lpfnWndProc = glProc;
  wc.lpszClassName = L"SimplicialGL";
  RegisterClassExW(&wc);
  wc.style = CS_HREDRAW | CS_VREDRAW;
  wc.lpfnWndProc = editProc;
  wc.lpszClassName = L"SimplicialEdit";
  wc.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_BTNFACE + 1);
  RegisterClassExW(&wc);
  wc.lpfnWndProc = operandProc;
  wc.lpszClassName = L"SimplicialOperands";
  RegisterClassExW(&wc);
  int sw = GetSystemMetrics(SM_CXSCREEN), sh = GetSystemMetrics(SM_CYSCREEN), w = std::min(1560, sw - 32),
      h = std::min(1010, sh - 60);
  HWND hwnd =
      CreateWindowExW(0, L"SimplicialStudio", L"SimplicialStudio — гомологии, когомологии и геометрия",
                      WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN, std::max(0, (sw - w) / 2),
                      std::max(0, (sh - h) / 2), w, h, nullptr, nullptr, instance, nullptr);
  if (!hwnd) {
    MessageBoxW(nullptr, L"Не удалось открыть приложение OpenGL.", L"SimplicialStudio",
                MB_OK | MB_ICONERROR);
    GdiplusShutdown(token);
    return 1;
  }
  ShowWindow(hwnd, show);
  UpdateWindow(hwnd);
  MSG msg;
  while (GetMessageW(&msg, nullptr, 0, 0) > 0) {
    TranslateMessage(&msg);
    DispatchMessageW(&msg);
  }
  GdiplusShutdown(token);
  return static_cast<int>(msg.wParam);
}
