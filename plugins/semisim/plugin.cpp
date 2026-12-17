//
//  plugins/semisim/plugin.cpp
//
//  MiniScript bindings for the semiconductor simulator: the C++ reference
//  engine (engine.h), as a device handle, and a general banded solver.
//
//      dev = semisim.create(hx, hz, mat, doping, names, workFn, params)
//      semisim.solveDC dev, {"gate": 10}       semisim.step dev, dt
//      semisim.current(dev, "drain")           semisim.fields(dev).phi
//      (see Fill below, or `info semisim.create` and friends, for the rest;
//      proto2d/semi2d.ms wraps all this in its Device interface)
//
//      x = semisim.bandSolve(rows, cols, vals, rhs, single=0)
//
//  Solves A x = rhs for a sparse banded matrix A given as triplets: A[rows[k],
//  cols[k]] += vals[k] (duplicates are summed, so assembly code can just add
//  contributions).  rhs may also be a list of right-hand sides (lists of equal
//  length); they share one factorization, and x is then a list of solutions.
//  The band widths are found from the triplets.  Banded LU with partial
//  pivoting (semisim::BandLU, as LAPACK's dgbtrf/dgbtrs).  With single=1 the factorization
//  and solve run in float32, to test whether float32 is adequate; otherwise in
//  float64.  Returns the solution as a list, or an error value.
//

#include "Plugin.h"
#include "macros.h"
#include "engine.h"
#include <vector>
#include <cmath>
#include <algorithm>

using namespace MiniScript;

namespace {

template <typename T>
Value Solve(long n, long kl, long ku, const ValueList& rows, const ValueList& cols,
            const ValueList& vals, const std::vector<ValueList>& rhsList, bool multi) {
	semisim::BandLU<T> lu;
	lu.Resize(n, kl, ku);
	long m = rows.Count();
	for (long k = 0; k < m; k++) {
		lu.Add((long)rows[k].DoubleValue(), (long)cols[k].DoubleValue(), (T)vals[k].DoubleValue());
	}
	long bad = lu.Factor();
	if (bad >= 0) {
		return ErrorTypes::RuntimeError(String("semisim.bandSolve: matrix is singular (zero pivot at row ")
			+ String::Format((int)bad) + ")");
	}
	ValueList all;
	std::vector<T> b((size_t)n);
	for (const ValueList& rhs : rhsList) {
		for (long i = 0; i < n; i++) b[i] = (T)rhs[i].DoubleValue();
		lu.Solve(b.data());
		ValueList out;
		for (long i = 0; i < n; i++) out.Add(Value((double)b[i]));
		if (!multi) return DynamicList(out);
		all.Add(DynamicList(out));
	}
	return DynamicList(all);
}

bool IsNumberList(Value v) {
	return v.Type() == ValueType::List;
}


//----------------------------------------------------------------------
// Device handles

void FreeDevice(void* p) {
	delete (semisim::Device*)p;
}

semisim::Device* DeviceOf(Value v) {
	if (!v.IsHandle()) return nullptr;
	if (GCManager::GetHandle(v).Callback != &FreeDevice) return nullptr;
	return (semisim::Device*)v.HandlePtr();
}

#define DEVICE_ARG(fn) \
	semisim::Device* dev = DeviceOf(context.GetVar("dev")); \
	if (dev == nullptr) return IntrinsicResult(ErrorTypes::RuntimeError("semisim." fn ": dev must be a device from semisim.create"));

#define NODE_ARG(fn) \
	int node = dev->FindNode(std::string(context.GetVar("name").ToString().c_str())); \
	if (node < 0) return IntrinsicResult(ErrorTypes::RuntimeError(String("semisim." fn ": no node named ") + context.GetVar("name").ToString()));

bool ReadNumbers(Value v, std::vector<double>& out, long n = -1) {
	if (v.Type() != ValueType::List) return false;
	ValueList l = v.GetList();
	if (n >= 0 && l.Count() != n) return false;
	out.resize((size_t)l.Count());
	for (long i = 0; i < l.Count(); i++) {
		if (l[i].Type() != ValueType::Number) return false;
		out[i] = l[i].DoubleValue();
	}
	return true;
}

Value NumberList(const std::vector<double>& v) {
	ValueList out;
	for (double x : v) out.Add(Value(x));
	return DynamicList(out);
}

Value DictNumber(ValueDict& d, const char* key, double dflt) {
	Value v = d.Lookup(Value(String(key)), Value::Null);
	return v.Type() == ValueType::Number ? v : Value(dflt);
}

// The engine parameters in an optional map (see create).
static semisim::Params ReadParams(Value vp) {
	semisim::Params params;
	if (vp.Type() != ValueType::Map) return params;
	ValueDict d = vp.GetDict();
	params.ni = DictNumber(d, "ni", params.ni).DoubleValue();
	params.mun = DictNumber(d, "mun", params.mun).DoubleValue();
	params.mup = DictNumber(d, "mup", params.mup).DoubleValue();
	params.tau = DictNumber(d, "tau", params.tau).DoubleValue();
	params.single = DictNumber(d, "single", 0).DoubleValue() != 0;
	params.threads = (int)DictNumber(d, "threads", 0).DoubleValue();
	params.tol = DictNumber(d, "tol", params.tol).DoubleValue();
	params.reuse = DictNumber(d, "reuse", params.reuse).DoubleValue();
	params.method = (int)DictNumber(d, "gummel", params.method).DoubleValue();
	params.gummelMax = (int)DictNumber(d, "gummelMax", params.gummelMax).DoubleValue();
	params.gummelInner = (int)DictNumber(d, "gummelInner", params.gummelInner).DoubleValue();
	params.gummelRelax = DictNumber(d, "gummelRelax", params.gummelRelax ? 1 : 0).DoubleValue() != 0;
	params.gummelDtDC = DictNumber(d, "gummelDtDC", params.gummelDtDC).DoubleValue();
	params.linear = (int)DictNumber(d, "linear", params.linear).DoubleValue();
	params.tilesAbove = (int)DictNumber(d, "tilesAbove", params.tilesAbove).DoubleValue();
	params.linearTol = DictNumber(d, "linearTol", params.linearTol).DoubleValue();
	params.tileSize = (int)DictNumber(d, "tileSize", params.tileSize).DoubleValue();
	params.tileOverlap = (int)DictNumber(d, "tileOverlap", params.tileOverlap).DoubleValue();
	params.tileRefactorIters = (int)DictNumber(d, "tileRefactorIters", params.tileRefactorIters).DoubleValue();
	params.maxDphi = DictNumber(d, "maxDphi", params.maxDphi).DoubleValue();
	params.skipIdle = DictNumber(d, "skipIdle", params.skipIdle ? 1 : 0).DoubleValue() != 0;
	params.idleTol = DictNumber(d, "idleTol", params.idleTol).DoubleValue();
	params.repeatable = DictNumber(d, "repeatable", params.repeatable ? 1 : 0).DoubleValue() != 0;
	params.predict = DictNumber(d, "predict", 0).DoubleValue() != 0;
	return params;
}

// Fill a new device's cells from the script's per-cell lists, build it, and
// return its handle (or an error, deleting it).
static IntrinsicResult FinishDevice(semisim::Device* dev, Context* context, const char* fn) {
	long N = dev->N;
	std::vector<double> doping, wf;
	auto fail = [&](String msg) {
		delete dev;
		return IntrinsicResult(ErrorTypes::RuntimeError(String("semisim.") + String(fn) + String(": ") + msg));
	};
	if (!ReadNumbers(context->GetVar("doping"), doping, N)) return fail("doping must be a list of numbers, one per cell");
	if (!ReadNumbers(context->GetVar("workFn"), wf, N)) return fail("workFn must be a list of numbers, one per cell");
	Value vm = context->GetVar("mat"), vn = context->GetVar("names");
	if (vm.Type() != ValueType::List || vm.GetList().Count() != N)
		return fail("mat must be a list of material names, one per cell");
	if (vn.Type() != ValueType::List || vn.GetList().Count() != N)
		return fail("names must be a list (node name or null), one per cell");
	ValueList ml = vm.GetList(), nl = vn.GetList();
	for (long c = 0; c < N; c++) {
		std::string mname = ml[c].ToString().c_str();
		if (mname == "si") dev->mat[c] = semisim::Material::Silicon;
		else if (mname == "ox") dev->mat[c] = semisim::Material::Oxide;
		else if (mname == "vac") dev->mat[c] = semisim::Material::Vacuum;
		else if (mname == "metal") dev->mat[c] = semisim::Material::Metal;
		else return fail(String("unknown material ") + ml[c].ToString());
		dev->doping[c] = doping[c];
		dev->workFn[c] = wf[c];
		if (!nl[c].IsNull()) dev->cellName[c] = nl[c].ToString().c_str();
	}
	std::string err;
	if (!dev->Build(err)) return fail(String(err.c_str()));
	return IntrinsicResult(Value::NewHandle(dev, &FreeDevice));
}

void FillDevice(ValueDict& m) {
	Intrinsic f;

	f = Intrinsic::Create("");
	f.AddParam("hx");
	f.AddParam("hz");
	f.AddParam("mat");
	f.AddParam("doping");
	f.AddParam("names");
	f.AddParam("workFn");
	f.AddParam("params", Value::Null);
	f.set_Code(INTRINSIC_LAMBDA {
		std::vector<double> hx, hy{1.0}, hz;
		if (!ReadNumbers(context.GetVar("hx"), hx) || hx.empty())
			return IntrinsicResult(ErrorTypes::RuntimeError("semisim.create: hx must be a list of column widths"));
		if (!ReadNumbers(context.GetVar("hz"), hz) || hz.empty())
			return IntrinsicResult(ErrorTypes::RuntimeError("semisim.create: hz must be a list of row heights"));
		Value vp = context.GetVar("params");
		if (vp.Type() == ValueType::Map) {
			Value vy = vp.GetDict().Lookup(Value(String("hy")), Value::Null);
			if (!vy.IsNull() && (!ReadNumbers(vy, hy) || hy.empty()))
				return IntrinsicResult(ErrorTypes::RuntimeError("semisim.create: params.hy must be a list of depths"));
		}
		return FinishDevice(new semisim::Device(hx, hy, hz, ReadParams(vp)), &context, "create");
	});
	m.SetValue("create", WithNote(f,
		"Make a device: column widths hx, row heights hz, and per cell (c = (ix*Ny + iy)*Nz + iz) a material "
		"(\"si\", \"ox\", \"vac\" or \"metal\"), net doping, node name (metal; null for none) and "
		"work-function offset; params is an optional map of ni, mun, mup, tau, single, threads, tol, reuse, "
		"linear, tilesAbove, linearTol, maxDphi, skipIdle, idleTol, tileSize, tileOverlap, tileRefactorIters, repeatable (see setSolver), and hy: "
		"a list of depths (y) for a 3D device (default [1]: a 2D slice of unit depth).  Labels the metal "
		"into nodes and solves equilibrium; returns the device"));

	f = Intrinsic::Create("");
	f.AddParam("columns");
	f.AddParam("hz");
	f.AddParam("mat");
	f.AddParam("doping");
	f.AddParam("names");
	f.AddParam("workFn");
	f.AddParam("params", Value::Null);
	f.set_Code(INTRINSIC_LAMBDA {
		std::vector<double> cv, hz;
		if (!ReadNumbers(context.GetVar("columns"), cv) || cv.empty() || cv.size() % 4 != 0)
			return IntrinsicResult(ErrorTypes::RuntimeError("semisim.createColumns: columns must be a list of x0, y0, wx, wy for each column"));
		if (!ReadNumbers(context.GetVar("hz"), hz) || hz.empty())
			return IntrinsicResult(ErrorTypes::RuntimeError("semisim.createColumns: hz must be a list of row heights"));
		std::vector<semisim::Column> cols;
		for (size_t i = 0; i < cv.size(); i += 4) {
			if (!(cv[i+2] > 0) || !(cv[i+3] > 0))
				return IntrinsicResult(ErrorTypes::RuntimeError("semisim.createColumns: column sizes must be positive"));
			cols.push_back({cv[i], cv[i+1], cv[i+2], cv[i+3]});
		}
		return FinishDevice(new semisim::Device(cols, hz, ReadParams(context.GetVar("params"))), &context, "createColumns");
	});
	m.SetValue("createColumns", WithNote(f,
		"Make a device on a column mesh: columns is a flat list of x0, y0, wx, wy (an x-y rectangle) for "
		"each column; the columns tile a rectangle, of any sizes (neighbors are found from shared edges), "
		"and each is a stack of rows of heights hz.  Cell c = k*Nz + iz is row iz of column k; mat, "
		"doping, names, workFn and params as for create.  Uses the sparse solvers (see setSolver's linear)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("nodes")
		ValueList out;
		for (const semisim::Node& nd : dev->nodes) {
			ValueDict d;
			d.SetValue("name", String(nd.name.c_str()));
			d.SetValue("v", Value(nd.v));
			d.SetValue("floating", Value::Truth(nd.floating));
			d.SetValue("q0", Value(nd.q0));
			d.SetValue("ohmic", Value::Truth(nd.ohmic));
			out.Add(DynamicMap(d));
		}
		return IntrinsicResult(DynamicList(out));
	});
	m.SetValue("nodes", WithNote(f,
		"Return a list of the device's nodes, as maps of name, v, floating, q0 and ohmic"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("pieces")
		ValueList out;
		for (const auto& piece : dev->pieces) {
			ValueList cells;
			for (int c : piece) cells.Add(Value((double)c));
			out.Add(DynamicList(cells));
		}
		return IntrinsicResult(DynamicList(out));
	});
	m.SetValue("pieces", WithNote(f,
		"Return the device's conductors: a list of lists of metal cell indexes"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("name");
	f.AddParam("v", Value::Null);
	f.AddParam("floating", Value::Null);
	f.AddParam("charge", Value::Null);
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("setNode")
		NODE_ARG("setNode")
		Value v = context.GetVar("v"), fl = context.GetVar("floating"), q = context.GetVar("charge");
		if (!v.IsNull()) dev->SetVoltage(node, v.DoubleValue());
		if (!fl.IsNull()) {
			if (fl.BoolValue()) dev->SetFloating(node, q.IsNull() ? dev->NodeCharge(node) : q.DoubleValue());
			else dev->SetDriven(node);
		} else if (!q.IsNull()) {
			dev->nodes[node].q0 = q.DoubleValue();
		}
		return IntrinsicResult::Null;
	});
	m.SetValue("setNode", WithNote(f,
		"Change a node: set its voltage v, make it floating (1) or driven (0), and set the charge a "
		"floating node keeps (default: its present charge).  Null arguments leave things unchanged"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("biases", Value::Null);
	f.AddParam("maxStep", Value(4));
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("solveDC")
		std::vector<int> which;
		std::vector<double> volts;
		Value vb = context.GetVar("biases");
		if (vb.Type() == ValueType::Map) {
			ValueDict d = vb.GetDict();
			for (Value key : d.Keys()) {
				int k = dev->FindNode(std::string(key.ToString().c_str()));
				if (k < 0) return IntrinsicResult(ErrorTypes::RuntimeError(String("semisim.solveDC: no node named ") + key.ToString()));
				which.push_back(k);
				volts.push_back(d.Lookup(key, Value::Null).DoubleValue());
			}
		}
		bool ok = dev->SolveDC(which, volts, context.GetVar("maxStep").DoubleValue());
		return IntrinsicResult(Value::Truth(ok));
	});
	m.SetValue("solveDC", WithNote(f,
		"Steady state with driven nodes at new voltages (a map of name: V; others unchanged), by "
		"continuation from the present state.  Returns 1, or 0 on failure (see semisim.status)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("dt");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("step")
		return IntrinsicResult(Value::Truth(dev->Step(context.GetVar("dt").DoubleValue())));
	});
	m.SetValue("step", WithNote(f,
		"One backward-Euler time step of length dt to the present node voltages (split in halves "
		"if Newton fails).  Returns 1, or 0 on failure"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("name");
	f.AddParam("conductionOnly", Value(0));
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("current")
		NODE_ARG("current")
		return IntrinsicResult(Value(dev->TerminalCurrent(node, context.GetVar("conductionOnly").BoolValue())));
	});
	m.SetValue("current", WithNote(f,
		"Conventional current from a node into the device: conduction plus, after a time step, "
		"displacement current (conductionOnly=1 leaves that out)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("name");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("charge")
		NODE_ARG("charge")
		return IntrinsicResult(Value(dev->NodeCharge(node)));
	});
	m.SetValue("charge", WithNote(f, "Charge on a node's metal"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("fields")
		ValueDict d;
		d.SetValue("phi", NumberList(dev->phi));
		d.SetValue("n", NumberList(dev->n));
		d.SetValue("p", NumberList(dev->p));
		return IntrinsicResult(DynamicMap(d));
	});
	m.SetValue("fields", WithNote(f,
		"Return the present potential and carrier densities, as a map of lists phi, n and p (one entry per cell)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("status")
		ValueDict d;
		d.SetValue("time", Value(dev->time));
		d.SetValue("lastDt", dev->lastDt > 0 ? Value(dev->lastDt) : Value::Null);
		d.SetValue("newtonTotal", Value((double)dev->newtonTotal));
		d.SetValue("lastIterations", Value((double)dev->lastIterations));
		d.SetValue("message", String(dev->message.c_str()));
		d.SetValue("tAssemble", Value(dev->tAssemble));
		d.SetValue("tFactor", Value(dev->tFactor));
		d.SetValue("tSolve", Value(dev->tSolve));
		d.SetValue("strips", Value((double)dev->StripCount()));
		d.SetValue("iterCount", Value((double)dev->iterCount));
		d.SetValue("factorCount", Value((double)dev->factorCount));
		d.SetValue("lastFactors", Value((double)dev->lastFactors));
		d.SetValue("linearCount", Value((double)dev->linearCount));
		d.SetValue("solver", String(!dev->UseSparse() ? "band" : dev->SparseDirect() ? "sparse LU" : dev->SparseTiles() ? "tiles" : "GMRES+ILU"));
		d.SetValue("gmresIterations", Value((double)dev->LastLinearIterations()));
		d.SetValue("tiles", Value((double)dev->TileCount()));
		d.SetValue("gmresTotal", Value((double)dev->gmresTotal));
		d.SetValue("activeUnknowns", Value((double)dev->tileActive));
		d.SetValue("separator", Value((double)dev->SeparatorCells()));
		return IntrinsicResult(DynamicMap(d));
	});
	m.SetValue("status", WithNote(f,
		"Return a map of time, lastDt (null after a DC solve), newtonTotal (iterations in the last "
		"DC solve), lastIterations, message (the last warning), and tAssemble, tFactor and tSolve "
		"(cumulative seconds in Newton assembly, factorization and solves), strips (strips "
		"the Newton solver factors in parallel), iterCount and factorCount (cumulative Newton "
		"iterations and factorizations) and lastFactors (factorizations in the last Newton call); "
		"with Gummel, iterCount counts outer iterations and linearCount the scalar linear solves; "
		"solver (\"band\", \"sparse LU\", \"tiles\" or \"GMRES+ILU\"), gmresIterations (in the last solve), "
		"gmresTotal (cumulative, tiles), tiles (the tile count) and activeUnknowns (tiles: unknowns solved in the last "
		"iteration, the rest idle), and separator (the cells a plane across the mesh's narrower middle "
		"cuts, which the automatic solver choice compares with tilesAbove)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("carrier", Value(String("both")));
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("currentDensity")
		std::string carrier = context.GetVar("carrier").ToString().c_str();
		std::vector<double> jx, jy, jz;
		dev->CurrentDensity(carrier == "n" ? 'n' : carrier == "p" ? 'p' : 'b', jx, jy, jz);
		ValueList out;
		out.Add(NumberList(jx));
		if (!dev->tensor || dev->Ny > 1) out.Add(NumberList(jy));
		out.Add(NumberList(jz));
		return IntrinsicResult(DynamicList(out));
	});
	m.SetValue("currentDensity", WithNote(f,
		"Conventional current density per cell, averaged from its faces, as [Jx, Jz] (2D) or [Jx, Jy, Jz] (3D); carrier is "
		"\"n\", \"p\" or \"both\""));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("single");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("setSingle")
		dev->params.single = context.GetVar("single").BoolValue();
		return IntrinsicResult::Null;
	});
	m.SetValue("setSingle", WithNote(f,
		"Do the device's Newton linear solves in float32 (1) or float64 (0)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("threads", Value(0));
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("setThreads")
		dev->params.threads = (int)context.GetVar("threads").DoubleValue();
		return IntrinsicResult::Null;
	});
	m.SetValue("setThreads", WithNote(f,
		"Factor the device's Newton systems in this many strips, one thread each (0: automatic; "
		"1: plain band LU)"));

	f = Intrinsic::Create("");
	f.AddParam("dev");
	f.AddParam("options");
	f.set_Code(INTRINSIC_LAMBDA {
		DEVICE_ARG("setSolver")
		Value vo = context.GetVar("options");
		if (vo.Type() != ValueType::Map)
			return IntrinsicResult(ErrorTypes::RuntimeError("semisim.setSolver: options must be a map"));
		ValueDict d = vo.GetDict();
		semisim::Params& p = dev->params;
		p.single = DictNumber(d, "single", p.single ? 1 : 0).DoubleValue() != 0;
		p.threads = (int)DictNumber(d, "threads", p.threads).DoubleValue();
		p.tol = DictNumber(d, "tol", p.tol).DoubleValue();
		p.reuse = DictNumber(d, "reuse", p.reuse).DoubleValue();
		p.method = (int)DictNumber(d, "gummel", p.method).DoubleValue();
		p.gummelMax = (int)DictNumber(d, "gummelMax", p.gummelMax).DoubleValue();
		p.gummelInner = (int)DictNumber(d, "gummelInner", p.gummelInner).DoubleValue();
		p.gummelRelax = DictNumber(d, "gummelRelax", p.gummelRelax ? 1 : 0).DoubleValue() != 0;
		p.gummelDtDC = DictNumber(d, "gummelDtDC", p.gummelDtDC).DoubleValue();
		p.linear = (int)DictNumber(d, "linear", p.linear).DoubleValue();
		p.tilesAbove = (int)DictNumber(d, "tilesAbove", p.tilesAbove).DoubleValue();
		p.linearTol = DictNumber(d, "linearTol", p.linearTol).DoubleValue();
		p.tileSize = (int)DictNumber(d, "tileSize", p.tileSize).DoubleValue();
		p.tileOverlap = (int)DictNumber(d, "tileOverlap", p.tileOverlap).DoubleValue();
		p.tileRefactorIters = (int)DictNumber(d, "tileRefactorIters", p.tileRefactorIters).DoubleValue();
		p.maxDphi = DictNumber(d, "maxDphi", p.maxDphi).DoubleValue();
		p.skipIdle = DictNumber(d, "skipIdle", p.skipIdle ? 1 : 0).DoubleValue() != 0;
		p.idleTol = DictNumber(d, "idleTol", p.idleTol).DoubleValue();
		p.repeatable = DictNumber(d, "repeatable", p.repeatable ? 1 : 0).DoubleValue() != 0;
		p.predict = DictNumber(d, "predict", p.predict ? 1 : 0).DoubleValue() != 0;
		Value vd = d.Lookup(Value(String("dumpPath")), Value::Null);
		if (!vd.IsNull()) dev->dumpPath = vd.ToString().c_str();
		dev->dumpLeft = (int)DictNumber(d, "dumpCount", dev->dumpLeft).DoubleValue();
		return IntrinsicResult::Null;
	});
	m.SetValue("setSolver", WithNote(f,
		"Change solver settings from a map with any of: single (float32 linear solves), threads "
		"(strips; 0 automatic), tol (Newton convergence, default 1e-8: largest potential step "
		"in VT and relative density step), reuse (0: factor every Newton iteration; r > 0: keep "
		"the factored Jacobian across iterations and steps, refactoring when an iteration fails "
		"to shrink the step by the ratio r, e.g. 0.5), gummel (1: solve by Gummel iteration instead "
		"of coupled Newton; tol then bounds each outer iteration's changes), gummelMax (outer "
		"iterations allowed, default 400), gummelInner (Poisson Newton iterations per outer "
		"iteration, default 1), gummelRelax (1: in transients, give Gummel's Poisson step the "
		"carriers' conductivity, for steps much longer than the dielectric relaxation time), linear "
		"(linear solver: 0 automatic (banded in 2D; in 3D sparse LU, or tiles when the mesh's separator, "
		"the cells cut by a plane across its narrower middle, exceeds tilesAbove, default 500), 1 banded, "
		"2 sparse (direct LU where available, else GMRES + ILU), 3 GMRES + ILU, 4 GMRES + tiles), linearTol "
		"(GMRES tolerance, default 1e-8), tileSize and tileOverlap (tile columns, default 24 and 2), "
		"maxDphi (Newton's largest potential change per iteration, VT, default 4), "
		"skipIdle (tiles, in transients: 1, the default, solves only the tiles whose scaled residual is above "
		"idleTol (default 0.05; 0: tol), leaving the rest fixed; 0: all), "
		"tileRefactorIters (refactor the tiles once stale factors have cost this many extra GMRES iterations, default 20), "
		"repeatable (1: set up the tiles one at a time so runs repeat exactly; 0, the default: in parallel, faster), "
		"predict (1: start each time step from the last step's changes, extrapolated); and, "
		"for solver experiments, dumpPath and dumpCount (write the next dumpCount Newton Jacobians "
		"to dumpPath_K.bin)"));
}

void Fill(ValueDict& m) {
	Intrinsic f;

	f = Intrinsic::Create("");
	f.AddParam("rows");
	f.AddParam("cols");
	f.AddParam("vals");
	f.AddParam("rhs");
	f.AddParam("single", Value(0));
	f.set_Code(INTRINSIC_LAMBDA {
		Value vr = context.GetVar("rows"), vc = context.GetVar("cols");
		Value vv = context.GetVar("vals"), vb = context.GetVar("rhs");
		if (!IsNumberList(vr)) return IntrinsicResult(ErrorTypes::TypeError("list", vr));
		if (!IsNumberList(vc)) return IntrinsicResult(ErrorTypes::TypeError("list", vc));
		if (!IsNumberList(vv)) return IntrinsicResult(ErrorTypes::TypeError("list", vv));
		if (!IsNumberList(vb)) return IntrinsicResult(ErrorTypes::TypeError("list", vb));
		ValueList rows = vr.GetList(), cols = vc.GetList(), vals = vv.GetList(), rhs = vb.GetList();
		// one right-hand side, or a list of them
		bool multi = rhs.Count() > 0 && rhs[0].Type() == ValueType::List;
		std::vector<ValueList> rhsList;
		if (multi) {
			for (long k = 0; k < rhs.Count(); k++) {
				if (rhs[k].Type() != ValueType::List) return IntrinsicResult(ErrorTypes::TypeError("list", rhs[k]));
				rhsList.push_back(rhs[k].GetList());
				if (rhsList.back().Count() != rhsList[0].Count()) {
					return IntrinsicResult(ErrorTypes::RuntimeError(
						"semisim.bandSolve: right-hand sides must all be the same length"));
				}
			}
		} else {
			rhsList.push_back(rhs);
		}
		long n = rhsList[0].Count(), nnz = rows.Count();
		if (cols.Count() != nnz || vals.Count() != nnz) {
			return IntrinsicResult(ErrorTypes::RuntimeError(
				"semisim.bandSolve: rows, cols and vals must be the same length"));
		}
		if (n == 0) { ValueList empty; return IntrinsicResult(DynamicList(empty)); }
		// band widths, and index checks
		long kl = 0, ku = 0;
		for (long k = 0; k < nnz; k++) {
			if (rows[k].Type() != ValueType::Number) return IntrinsicResult(ErrorTypes::TypeError("number", rows[k]));
			if (cols[k].Type() != ValueType::Number) return IntrinsicResult(ErrorTypes::TypeError("number", cols[k]));
			long i = (long)rows[k].DoubleValue(), j = (long)cols[k].DoubleValue();
			if (i < 0 || i >= n || j < 0 || j >= n) {
				return IntrinsicResult(ErrorTypes::RuntimeError(
					"semisim.bandSolve: index out of range for a system of size " + String::Format((int)n)));
			}
			kl = std::max(kl, i - j);
			ku = std::max(ku, j - i);
		}
		if ((double)(2*kl + ku + 1) * (double)n > 2e8) {
			return IntrinsicResult(ErrorTypes::RuntimeError(
				"semisim.bandSolve: band too wide for the system size (number the unknowns along the short dimension)"));
		}
		bool single = context.GetVar("single").BoolValue();
		Value result = single ? Solve<float>(n, kl, ku, rows, cols, vals, rhsList, multi)
		                      : Solve<double>(n, kl, ku, rows, cols, vals, rhsList, multi);
		return IntrinsicResult(result);
	});
	m.SetValue("bandSolve", WithNote(f,
		"Solve A x = rhs for a sparse banded A given as triplets (A[rows[k], cols[k]] += vals[k]); "
		"returns x as a list.  rhs may be a list of right-hand sides, which share one factorization; "
		"x is then a list of solutions.  single=1 computes in float32 instead of float64"));

	FillDevice(m);
}

bool Init() {
	return PluginAddModule<&Fill>("semisim");
}

} // namespace

MS_PLUGIN(semisim, "0.1", Init, nullptr, nullptr, nullptr)
