/*******************************************************************************
 * Copyright (C) 2024-2025 Rick Wertenbroek
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include "../versions/versions.h"
#include "modes/binarysapphire2binary.h"
#include "utils/xcf.h"

#include "containers/bitvector.h"
#include "utils/sparse_genotype.h"

#include "utils/sapphire/fs.hpp"
#include "utils/sapphire/het_info.hpp"
#include "utils/sapphire/het_info_loader.hpp"

template<typename T>
std::ostream & operator<<(std::ostream & os, std::vector<T> vec)
{
    os << "{ ";
    std::copy(vec.begin(), vec.end(), std::ostream_iterator<T>(os, " "));
    os << "}";
    return os;
}

std::string bcf_to_string(bcf1_t *line, bcf_hdr_t *hdr) {
	auto contig = bcf_hdr_id2name(hdr, line->rid);
	auto pos1 = line->pos; // Is 1 based and not 0 based
	auto id = std::string(line->d.id);
	auto ref = std::string(line->d.allele[0]);
	auto alt = std::string(line->d.allele[1]);
	std::string result(contig);
	result += "\t" + std::to_string(pos1+1); // Is 1 based and not 0 based
	result += "\t" + id;
	result += "\t" + ref;
	result += "\t" + alt;

	return result;
}

class VCFLineWork {
public:
	VCFLineWork() : vcf_line_num(0) {}
	VCFLineWork(size_t vcf_line_num) : vcf_line_num(vcf_line_num) {}
	VCFLineWork(HetInfo& hi, size_t id) : vcf_line_num(hi.vcf_line) {
		updated_data[id] = hi;
	}

	size_t vcf_line_num;
	std::map<size_t, HetInfo> updated_data;
};

void insert_in_work(std::map<size_t, VCFLineWork>& work, HetInfo& hi, size_t id) {
	if (auto work_line = work.find(hi.vcf_line); work_line != work.end()) {
		work_line->second.updated_data[id] = hi;
	} else {
		work[hi.vcf_line] = VCFLineWork(hi, id);
	}
}

void fill_work_from_himm(std::map<size_t, VCFLineWork>& work, HetInfoMemoryMap& himm) {
	// For all samples
	for (size_t i = 0; i < himm.num_samples; ++i) {
		// Get Het variants
		std::vector<HetInfo> his;
		himm.fill_het_info(his, i);

		// For all het variants
		for (auto& hi : his) {
		// If it has been rephased (>1.0)
			if (!std::isnan(hi.pp) && hi.pp > 1.0) {
				// Insert in work
				insert_in_work(work, hi, i);
			}
		}
	}
}

binarysapphire2binary::binarysapphire2binary(std::string _region, float _minmaf, int _nthreads, int _mode, bool _drop_info)
{
	nthreads = _nthreads;
	region = _region;
}

binarysapphire2binary::~binarysapphire2binary()
{
}

int32_t binarysapphire2binary::parse_genotypes(xcf_reader& XR, const uint32_t idx_file)
{
	//Get type of record
	const int32_t type = XR.typeRecord(idx_file);
	int32_t n_elements = XR.ind_names[idx_file].size();
	if (type == RECORD_BCFVCF_GENOTYPE) {
		vrb.error("BCF/VCF record in binarysapphire2binary mode !");
		XR.readRecord(idx_file, reinterpret_cast< char** > (&sparse_int_buf));
	}
	else if (type == RECORD_BINARY_GENOTYPE) {
		vrb.error("Record is Binary Genotype (unphased), cannot update unphased data");
		XR.readRecord(idx_file, reinterpret_cast< char** > (&binary_bit_buf.bytes));
	}
	else if (type == RECORD_BINARY_HAPLOTYPE) {
		XR.readRecord(idx_file, reinterpret_cast< char** > (&binary_bit_buf.bytes));
	}
	else if (type == RECORD_SPARSE_GENOTYPE) {
		vrb.error("Record is Sparse Genotype (unphased), cannot update unphased data");
		n_elements = XR.readRecord(idx_file, reinterpret_cast< char** > (&sparse_int_buf)) / sizeof(int32_t);
	}
	else if (type == RECORD_SPARSE_HAPLOTYPE) {
		n_elements = XR.readRecord(idx_file, reinterpret_cast< char** > (&sparse_int_buf)) / sizeof(int32_t);
	}
	else if (type == RECORD_SPARSE_PHASEPROBS) {
		n_elements = XR.readRecord(idx_file, reinterpret_cast< char** > (&sparse_int_buf)) / (2*sizeof(uint32_t));
	}
	else vrb.bullet("Unrecognized record type [" + stb.str(type) + "] at " + XR.chr + ":" + stb.str(XR.pos));

	return n_elements;
}

void binarysapphire2binary::convert(std::string finput, std::string foutput, std::string fsapphire)
{
	tac.clock();

	vrb.title("Converting from XCF+SAPPHIRE to XCF [Sparse/Genotype] + PP");

	vrb.bullet("SAPPHIRE file : " + stb.str(fsapphire));

	if (region.empty()) {
		vrb.bullet("Region        : All");
	} else {
		vrb.bullet("Region        : " + stb.str(region));
		vrb.error("SAPPHIRE update does not suppport the region option");
	}

	bool drop_info = false;

	//Opening XCF reader for input
	xcf_reader XR(region, nthreads);
	int32_t idx_file = XR.addFile(finput);

	//Get file type
	int32_t type = XR.typeFile(idx_file);
	if (type != FILE_BINARY) vrb.error("[" + finput + "] is not a XCF file");

	//Get sample IDs
	std::vector < std::string > samples;
	int32_t nsamples = XR.getSamples(idx_file, samples);
	vrb.bullet("#samples = " + stb.str(nsamples));

	binary_bit_buf.allocate(2 * nsamples);
	sparse_int_buf.resize(2 * nsamples, 0);

	//Opening XCF writer for output [false means NO records in BCF body but in external BIN file]
	xcf_writer XW(foutput, false, nthreads);

	size_t line_counter = 0;
	size_t errors = 0;
	size_t flipped_gts = 0;
	size_t updated_gts = 0;

	vrb.bullet("Generating workload from SAPPHIRE file...");

	HetInfoMemoryMap himm(fsapphire);
	std::map<size_t, VCFLineWork> work;
	fill_work_from_himm(work, himm);

	vrb.bullet("Workload ready, updating genotypes...");

	//Write header
	//XW.writeHeader(XR.sync_reader->readers[0].header, samples, string("XCFtools ") + string(XCFTLS_VERSION));
	bcf1_t* rec = XW.hts_record;
	XW.writeHeader(XR, std::string("XCFtools ") + std::string(XCFTLS_VERSION), !drop_info);

	//Buffer for input/output
	int32_t * input_buffer = (int32_t*)malloc(2 * nsamples * sizeof(int32_t));
	int32_t * output_buffer = (int32_t*)malloc(2 * nsamples * sizeof(int32_t));

	//Buffer for binary data
	bitvector binary_buffer = bitvector(2 * nsamples);

	//Buffer for phase probs
	float * probabilities = (float*)malloc(nsamples * sizeof(float));

	/*
	binary_bit_buf.allocate(2 * nsamples_input);
	sparse_int_buf.resize(2 * nsamples_input,0);
	uint32_t n_lines_rare = 0, n_lines_comm = 0;
	*/

	//Proceed with conversion
	uint32_t n_lines = 0;
	std::vector < uint32_t > n_target_types = std::vector < uint32_t > (RECORD_NUMBER_TYPES, 0);
	while (XR.nextRecord())
	{
		if (drop_info)
			XW.writeInfo(XR.chr, XR.pos, XR.ref, XR.alt, XR.rsid, XR.getAC(), XR.getAN());
		else
			XW.hts_record = XR.sync_lines[0];

		int32_t n_elements = parse_genotypes(XR,idx_file);
		const int32_t type = XR.typeRecord(idx_file);
		n_target_types[type]++;

		// Write record with SAPPHIRE changes
		if (auto work_line = work.find(line_counter); work_line != work.end()) {
			if (work_line->second.vcf_line_num != line_counter) {
				vrb.error("Work line is different from line counter !");
				vrb.error("Something went wrong in the machinery");
				errors++;
			} else {

				// Update GT
				if (type != RECORD_SPARSE_PHASEPROBS) {
					vrb.error("There is work to update a line that is not sparse nor has phase probabilities !");
					errors++;
				} else {
					auto &line_work = work_line->second.updated_data;

					/* For all possible genotypes check if they require to be updated
					 * Inverting the logic, i.e., for each line_work find the genotype to be updated
					 * should be more logical, but the sparse binary stucture is not really
					 * helping to do so (requires "find()" function)... So for now we do it
					 * this way. Anyways these are rare variants so it should be ok */
					for (size_t i = 0; i < n_elements; ++i) {
						sparse_genotype sg(sparse_int_buf[i]);
						/* Search if there is work to do */
						if (auto search = line_work.find(sg.idx); search != line_work.end()) {
							bool a0 = (bcf_gt_allele(search->second.a0)==1);
							bool a1 = (bcf_gt_allele(search->second.a1)==1);
							size_t prob_idx = n_elements+i;

							if (sg.al0 == sg.al1) vrb.error("Homozygous genotype !");
							if (sg.al0 != a0) flipped_gts++;

							// Update the value
							sg.al0 = a0;
							sg.al1 = a1;
							sparse_int_buf[i] = sg.get();
							float pp = *((float*)&sparse_int_buf[prob_idx]);
							if (std::isnan(pp)) vrb.error("Initial entry has NaN PP !");
							if (pp != search->second.pp) updated_gts++;
							*((float*)&sparse_int_buf[prob_idx]) = search->second.pp;
						}

					}
				}


#if 0

				for (auto todo : work_line->second.updated_data) {
					auto idx = todo.first;
					auto mini_idx0 = 2*idx;
					auto mini_idx1 = 2*idx+1;

					// Update GT
					if (type != RECORD_SPARSE_PHASEPROBS) {
						vrb.error("There is work to update a line that is not sparse nor has phase probabilities !");
						errors++;
					} else {
						std::vector<sparse_genotype> sgs;
						for (size_t i = 0; i < n_elements; ++i) {
							sgs.push_back(sparse_genotype(sparse_int_buf[i]));
						}
					}

					if (type==RECORD_BINARY_GENOTYPE) {
						vrb.error("Binary genotype is for unphased data");
						errors++;
						// No need to update anything since het is always "01" ("10" is missing)
					} else if (type==RECORD_BINARY_HAPLOTYPE) {
						// Only update if rephased, no need otherwise
						if (binary_bit_buf.get(mini_idx0) != todo.second.a0) {
							updated_gts++;
							binary_bit_buf.set(mini_idx0, todo.second.a0);
							binary_bit_buf.set(mini_idx1, todo.second.a1);
						}
					} else if (type==RECORD_SPARSE_GENOTYPE) {
						vrb.error("Binary genotype is for unphased data");
						errors++;
						// No need to update anything since het is always "01" ("10" is missing)
					} else if (type==RECORD_SPARSE_HAPLOTYPE) {
						// We don't know if the original file has mini idx0 or mini idx1 set, so search which one
						// This may seem slow, but it is sparse because there are not many elements, so this find is quite fast
						auto end = sparse_int_buf.begin() + n_elements;
						auto it0 = std::find(sparse_int_buf.begin(), end, mini_idx0);
						auto it1 = std::find(sparse_int_buf.begin(), end, mini_idx1);

						if ((it0 != end) && (it1 != end)) {
							vrb.print("Variant: " + bcf_to_string(XR.sync_lines[0], XR.sync_reader->readers[0].header));
							vrb.error("Sample " + std::to_string(idx) + " is hom alt, cannot rephase");
							errors++;
						}
						if ((it0 == end) && (it1 == end)) {
							vrb.print("Variant: " + bcf_to_string(XR.sync_lines[0], XR.sync_reader->readers[0].header));
							vrb.error("Sample " + std::to_string(idx) + " is hom ref, cannot rephase");
							errors++;
						} else {
							// Choose the correct iterator
							auto it = (it0 == end) ? it1 : it0;

							// The alt allele is the minor allele
							if (!major) {
								// a0 is alt
								if (todo.second.a0) {
									// Only update if rephased, no need otherwise
									if (*it != mini_idx0) {
										*it = mini_idx0;
										updated_gts++;
									}
								// a1 is alt
								} else {
									// Only update if rephased, no need otherwise
									if (*it != mini_idx1) {
										*it = mini_idx1;
										updated_gts++;
									}
								}
							// The ref allele is the minor allele
							} else {
								// a0 is alt
								if (todo.second.a0) {
									// Only update if rephased, no need otherwise
									// Because alt is not minor, the ref allele is encoded
									if (*it != mini_idx1) {
										*it = mini_idx1;
										updated_gts++;
									}
								// a1 is alt
								} else {
									// Only update if rephased, no need otherwise
									// Because alt is not minor, the ref allele is encoded
									if (*it != mini_idx0) {
										*it = mini_idx0;
										updated_gts++;
									}
								}
							}
							// Note: the code above could be optimized/refactored with XOR operators (similarly as below), but left expanded for clarity

							/* OLD CODE, works but updated_gts is incremented in all cases...
							// Set the index of a0 if a0, else a1
							*it = ((todo.second.a0 xor major) ? mini_idx0 : mini_idx1);
							updated_gts++;
							*/
						}
					}
				}

#endif
			}
		}

		//Write record
		if (type == RECORD_SPARSE_PHASEPROBS) {
			uint32_t total_size = n_elements * sizeof(int32_t) + n_elements * sizeof(float);
			char * merged_array = (char *)malloc(total_size);
			memcpy(merged_array, sparse_int_buf.data(), n_elements * sizeof(int32_t));
			memcpy(merged_array + n_elements * sizeof(int32_t), &sparse_int_buf[n_elements], n_elements * sizeof(float));
			XW.writeRecord(type, merged_array, total_size);
			free(merged_array);
		} else if (type == RECORD_SPARSE_GENOTYPE || type == RECORD_SPARSE_HAPLOTYPE) {
			XW.writeRecord(type, reinterpret_cast<char*>(sparse_int_buf.data()), n_elements * sizeof(int32_t));
		} else XW.writeRecord(type, binary_buffer.bytes, binary_buffer.n_bytes);

		//Verbose
		if (line_counter && ((line_counter) % 10000 == 0)) {
			vrb.bullet("Number of BCF records processed: [" + stb.str(n_target_types[RECORD_BINARY_GENOTYPE]) + " G, " +
				stb.str(n_target_types[RECORD_BINARY_HAPLOTYPE]) + " H, " +
				stb.str(n_target_types[RECORD_SPARSE_GENOTYPE]) + " SG, " +
				stb.str(n_target_types[RECORD_SPARSE_HAPLOTYPE]) + " SH, " +
				stb.str(n_target_types[RECORD_SPARSE_PHASEPROBS]) + " PP]");
			vrb.bullet("Updated GTs=" + stb.str(updated_gts) + " / flipped GTs=" + stb.str(flipped_gts) + " / errors=" + stb.str(errors));
		}

		line_counter++; /* This line counter is very important, it allows to update the work */
		/* To parallelize the work, line from VCF file could be used, or main variant file */

	}

	vrb.bullet("Number of BCF records processed: [" + stb.str(n_target_types[RECORD_BINARY_GENOTYPE]) + " G, " +
		stb.str(n_target_types[RECORD_BINARY_HAPLOTYPE]) + " H, " +
		stb.str(n_target_types[RECORD_SPARSE_GENOTYPE]) + " SG, " +
		stb.str(n_target_types[RECORD_SPARSE_HAPLOTYPE]) + " SH, " +
		stb.str(n_target_types[RECORD_SPARSE_PHASEPROBS]) + " PP]");
	vrb.bullet("Updated GTs=" + stb.str(updated_gts) + " / flipped GTs=" + stb.str(flipped_gts) + " / errors=" + stb.str(errors));

	// What is this ? Why the first record ?
	if (!drop_info) XW.hts_record = rec;
	//Close files
	XW.close();//always close XW first? important for multithreading if set
	XR.close();
}
