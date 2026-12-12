\\ Load after the matrix produced by verify_677_ratio_twelve_lattice.py.
\\ The Python verifier encloses the logarithms and checks the centered search.
default(recover, 0); \\ A failed check stops gp with exit status 1.
read("verify_677_genus2_lattice.gp");
{
my(scale_bits=22464,coefficient_bits=4957,index_bits=1398,search_bits=48000);
my(lower=centered_lattice_length_bits(lattice_rows,7,scale_bits));
if(lower<coefficient_bits+6 || scale_bits+index_bits+9-lower>2*search_bits,
    error("Insufficient lattice separation"));
print("Certified lattice length at least 2^",lower," and X < 2^",(scale_bits+index_bits+9-lower)/2,".");
print("Ratio twelve has only the product overlap (5, 8).");
}
