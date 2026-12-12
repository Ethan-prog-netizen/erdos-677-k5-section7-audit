\\ Load after the matrix produced by verify_677_ratio_two_lattice.py.
default(recover, 0); \\ A failed check stops gp with exit status 1.
read("verify_677_genus2_lattice.gp");
{
my(scale_bits=10000,coefficient_bits=2810,index_bits=655,search_bits=48000);
my(lower=centered_lattice_length_bits(lattice_rows,5,scale_bits));
if(lower<coefficient_bits+6 || scale_bits+index_bits+9-lower>2*search_bits,
    error("Insufficient lattice separation"));
print("Certified lattice length at least 2^",lower," and X < 2^",ceil((scale_bits+index_bits+9-lower)/2),".");
print("Ratio two has only the overlap (7, 8).");
}
