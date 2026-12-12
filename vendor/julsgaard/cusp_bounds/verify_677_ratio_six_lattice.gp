\\ Load after the matrix produced by verify_677_ratio_six_lattice.py.
default(recover, 0); \\ A failed check stops gp with exit status 1.
read("verify_677_genus2_lattice.gp");
{
my(scale_bits=21664,coefficient_bits=4769,index_bits=1238,search_bits=48000);
my(lower=centered_lattice_length_bits(lattice_rows,7,scale_bits));
if(lower<coefficient_bits+6 || scale_bits+index_bits+9-lower>2*search_bits,
    error("Insufficient lattice separation"));
print("Certified lattice length at least 2^",lower," and X < 2^",ceil((scale_bits+index_bits+9-lower)/2),".");
print("Ratio six has only the product overlaps (3, 4) and (5, 7).");
}
