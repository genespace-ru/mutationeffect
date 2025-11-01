package ru.biosoft.mutationeffect.data;

public class Interval {
	public int start, end; //[start,end)
	public Interval(int start, int end)
	{
		this.start = start;
		this.end = end;
	}
}
