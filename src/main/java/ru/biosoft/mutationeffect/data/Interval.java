package ru.biosoft.mutationeffect.data;

public class Interval implements Comparable<Interval> {
	public int from; //[from,to]
	public int to;
	public Interval(int from, int to)
	{
		this.from = from;
		this.to = to;
		if(to + 1 < from)
			throw new IllegalArgumentException();
	}
	public int getLength() {
		return to - from  + 1;
	}
	
	public boolean intersects(Interval that) {
		return that.to >= this.from && that.from <= this.to;
	}
	
	public Interval shift(int x) {
		return new Interval(from-x, to-x);
	}
	@Override
	public int compareTo(Interval i) {
		int res = Integer.compare( from, i.from );
        return res == 0 ? Integer.compare( to, i.to ) : res;
	}
	
	public boolean inside(Interval bounds) {
		return from >= bounds.from && to <= bounds.to;
	}
}
