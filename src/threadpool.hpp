#ifndef THREAD_POOL_HPP
#define THREAD_POOL_HPP

#include "std_include.hpp"

namespace thread_pool{

using std::size_t;
using std::views::iota;
using std::vector;

template<typename T> concept NonVoid = !std::same_as<T, void>;

template<NonVoid score_t> struct Instruction{
	vector<std::variant<std::function<void(size_t)>, std::function<score_t(size_t)> > > mapFuncs;
	vector<std::function<score_t(score_t, score_t)> > reduceFuncs;
	vector<score_t> zeros;
};

ChangeLog logTask("Task",
	"2026-02-12", "Chao Zhang", "Reorder executions for better cache hits", "patch",
	"2026-12-29", "Chao Zhang", "Clamp thread count to at least one", "patch",
	"2026-12-29", "Chao Zhang", "Replace busy-wait with atomic wait/notify", "patch");

template<NonVoid score_t, std::ranges::range Range> struct Task{
	Instruction<score_t> const *const instr;
	Range elementRange;
	
	Task(Instruction<score_t> const *const instr, Range elementRange) noexcept:
		instr(instr), elementRange(elementRange){}
	
	vector<score_t> operator()() const noexcept{
		vector<score_t> res = instr->zeros;
		for (size_t iElement : elementRange) {
			size_t iReduce = 0;
			for (auto &map : instr->mapFuncs) {
				if (std::holds_alternative<std::function<void(size_t)> >(map)) {
					std::get<std::function<void(size_t)> >(map)(iElement);
				}
				else {
					auto& reduce = instr->reduceFuncs[iReduce];
					res[iReduce] = reduce(res[iReduce], std::get<std::function<score_t(size_t)> >(map)(iElement));
					iReduce++;
				}
			}
		}
		return res;
	}
};


template<template<typename> class Scheduler, typename score_t> concept SCHEDULER = requires(Scheduler<score_t> scheduler, Instruction<score_t> const *const instr, size_t index){
    {Scheduler<score_t>{instr, index, index, index}} noexcept;
    {scheduler(index)} noexcept;
	{scheduler.getResults()} noexcept -> std::same_as<vector<vector<score_t> > >;
	requires NonVoid<score_t>;
};

template<typename score_t> class SimpleScheduler{
	vector<Task<score_t, std::ranges::iota_view<size_t, size_t> > > tasks;
	vector<vector<score_t> > results;

public:
	SimpleScheduler(Instruction<score_t> const *const instr, size_t nThreads, size_t iElementBegin, size_t iElementEnd) noexcept: results(nThreads){
		for (size_t iThread : iota((size_t) 0, nThreads)){
			tasks.emplace_back(instr, iota(iElementBegin + iThread * (iElementEnd - iElementBegin) / nThreads, iElementBegin + (iThread + 1) * (iElementEnd - iElementBegin) / nThreads));
		}
	}
	
	void operator()(size_t iThread) noexcept{
		results[iThread] = tasks[iThread]();
	}
	
	vector<vector<score_t> > getResults() noexcept{
		return std::move(results);
	}
};

template<typename TP> concept THREAD_POOL = requires(TP tp, Instruction<typename TP::score_t> const &instr, size_t index){
	{ TP{ index, index, index } } noexcept;
	{tp(instr)} noexcept -> std::same_as<vector<typename TP::score_t> >;
};

template<typename T, template<typename> class Scheduler> requires SCHEDULER<Scheduler, T> class ThreadPool{
public:
	using score_t = T;

private:
	struct Block{
		std::unique_ptr<Scheduler<score_t> > scheduler;
		size_t nWorkers = 0;
		std::atomic<size_t> readyCnt{0};
		std::atomic<bool> dataReady{false};
		std::atomic<bool> allDone{false};
		std::shared_ptr<Block> next;
	};
	
	static void work(std::shared_ptr<Block> block, size_t iThread) noexcept{
		while(block.get() != nullptr){
			block->dataReady.wait(false, std::memory_order_acquire);
			if (block->scheduler.get() != nullptr) (*block->scheduler)(iThread);
			if (block->nWorkers > 0 && block->readyCnt.fetch_add(1, std::memory_order_acq_rel) + 1 == block->nWorkers) {
				block->allDone.store(true, std::memory_order_release);
				block->allDone.notify_one();
			}
			block = block->next;
		}
	}
	
	std::shared_ptr<Block> block;
	vector<std::thread> threads;
	size_t nThreads, iElementBegin, iElementEnd;

public:
	ThreadPool(size_t nThreads, size_t iElementBegin, size_t iElementEnd) noexcept: nThreads(std::max<size_t>(1, nThreads)), iElementBegin(iElementBegin), iElementEnd(iElementEnd), block(new Block){
		for (size_t iThread : iota((size_t) 1, this->nThreads)){
			threads.emplace_back(&ThreadPool<score_t, Scheduler>::work, block, iThread);
		}
	}
	
	~ThreadPool() noexcept{
		block->dataReady.store(true, std::memory_order_release);
		block->dataReady.notify_all();
		for (std::thread &thread : threads){
			thread.join();
		}
	}
	
	vector<score_t> operator()(Instruction<score_t> const &instr) noexcept{
		if (nThreads <= 1) return Task<score_t, std::ranges::iota_view<size_t, size_t> >(&instr, iota(iElementBegin, iElementEnd))();
		block->scheduler.reset(new Scheduler<score_t>(&instr, nThreads, iElementBegin, iElementEnd));
		block->next.reset(new Block);
		block->nWorkers = nThreads - 1;
		block->dataReady.store(true, std::memory_order_release);
		block->dataReady.notify_all();
		if (block->scheduler.get() != nullptr) (*block->scheduler)(0);
		block->allDone.wait(false, std::memory_order_acquire);
		vector<vector<score_t> > results = block->scheduler->getResults();
		vector<score_t> res;
		for (size_t iReduce : iota((size_t) 0, instr.reduceFuncs.size())){
			auto reduce = instr.reduceFuncs[iReduce];
			score_t temp = instr.zeros[iReduce];
			for (size_t iThread: iota((size_t) 0, nThreads)){
				temp = reduce(temp, results[iThread][iReduce]);
			}
			res.push_back(temp);
		}
		block = block->next;
		return res;
	}
};

};
#endif